/*---------------------------------------------------------------------------*\

    DAFoam  : Discrete Adjoint with OpenFOAM
    Version : v5

\*---------------------------------------------------------------------------*/

#include "DAResidualContrailFoam.H"

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <string>

namespace Foam
{

defineTypeNameAndDebug(DAResidualContrailFoam, 0);
addToRunTimeSelectionTable(DAResidual, DAResidualContrailFoam, dictionary);

DAResidualContrailFoam::DAResidualContrailFoam(
    const word modelType,
    const fvMesh& mesh,
    const DAOption& daOption,
    const DAModel& daModel,
    const DAIndex& daIndex)
    : DAResidual(modelType, mesh, daOption, daModel, daIndex),
      setResidualClassMemberVector(
          U,
          dimensionSet(1, -2, -2, 0, 0, 0, 0)),
      setResidualClassMemberScalar(
          p,
          dimensionSet(1, -3, -1, 0, 0, 0, 0)),
      setResidualClassMemberScalar(
          T,
          dimensionSet(1, -1, -3, 0, 0, 0, 0)),
      setResidualClassMemberPhi(phi),
      setResidualClassMemberScalar(
          O2,
          dimensionSet(1, -3, -1, 0, 0, 0, 0)),
      setResidualClassMemberScalar(
          CO2,
          dimensionSet(1, -3, -1, 0, 0, 0, 0)),
      setResidualClassMemberScalar(
          H2O,
          dimensionSet(1, -3, -1, 0, 0, 0, 0)),
      massCouplingActive_(
          mesh_.time().controlDict().lookupOrDefault<Switch>(
              "massCouplingActive", false)),
      heatCouplingActive_(
          mesh_.time().controlDict().lookupOrDefault<Switch>(
              "heatCouplingActive", false)),
      vaporSink_(mesh_.thisDb().lookupObject<volScalarField>("vaporSink")),
      latentSource_(
          mesh_.thisDb().lookupObject<volScalarField>("latentSource")),
      momentSourceActive_(
          mesh_.time().controlDict().lookupOrDefault<Switch>(
              "momentSourceActive", false)),
      iH2O_(-1),
      thermo_(const_cast<psiReactionThermo&>(
          mesh_.thisDb().lookupObject<psiReactionThermo>(
              "thermophysicalProperties"))),
      composition_(thermo_.composition()),
      Y_(composition_.Y()),
      he_(thermo_.he()),
      rho_(const_cast<volScalarField&>(
          mesh_.thisDb().lookupObject<volScalarField>("rho"))),
      alphat_(const_cast<volScalarField&>(
          mesh_.thisDb().lookupObject<volScalarField>("alphat"))),
      psi_(const_cast<volScalarField&>(
          mesh_.thisDb().lookupObject<volScalarField>("thermo:psi"))),
      dpdt_(const_cast<volScalarField&>(
          mesh_.thisDb().lookupObject<volScalarField>("dpdt"))),
      K_(const_cast<volScalarField&>(
          mesh_.thisDb().lookupObject<volScalarField>("K"))),
      daTurb_(const_cast<DATurbulenceModel&>(
          daModel.getDATurbulenceModel())),
      turbulence_(const_cast<compressible::turbulenceModel&>(
          mesh_.thisDb().lookupObject<compressible::turbulenceModel>(
              compressible::turbulenceModel::propertiesName))),
      fvOptions_(fv::options::New(mesh)),
      MRF_(const_cast<IOMRFZoneListDF&>(
          mesh_.thisDb().lookupObject<IOMRFZoneListDF>("MRFProperties"))),
      pimple_(const_cast<fvMesh&>(mesh)),
      inertSpecie_(thermo_.get<word>("inertSpecie")),
      inertIndex_(composition_.species().find(inertSpecie_)),
      Sc_("Sc", dimless, 0.7),
      mixturePtr_(
          dynamic_cast<reactionMixtureType*>(&composition_)),
      reconstructActive_(false)
{
    if (inertIndex_ < 0)
    {
        FatalErrorInFunction
            << "Inert species " << inertSpecie_
            << " was not found in the multicomponent mixture."
            << exit(FatalError);
    }

    if (!mixturePtr_)
    {
        FatalErrorInFunction
            << "composition_ is not a multiComponentMixture<gasHThermoPhysics>."
            << exit(FatalError);
    }

    if (massCouplingActive_ || heatCouplingActive_)
    {
        const wordList additionalOldTime = daOption_.getAllOptions()
            .subDict("unsteadyAdjoint")
            .lookupOrDefault<wordList>("additionalOldTime", wordList{"None"});
        bool hasVaporSink = false;
        bool hasLatentSource = false;
        forAll(additionalOldTime, idxI)
        {
            if (additionalOldTime[idxI] == "vaporSink")
            {
                hasVaporSink = true;
            }
            if (additionalOldTime[idxI] == "latentSource")
            {
                hasLatentSource = true;
            }
        }
        if (massCouplingActive_ && !hasVaporSink)
        {
            FatalErrorInFunction
                << "massCouplingActive is true but vaporSink is missing from "
                << "unsteadyAdjoint.additionalOldTime: residuals would "
                << "silently evaluate against zero sources."
                << exit(FatalError);
        }
        if (heatCouplingActive_ && !hasLatentSource)
        {
            FatalErrorInFunction
                << "heatCouplingActive is true but latentSource is missing "
                << "from unsteadyAdjoint.additionalOldTime: residuals would "
                << "silently evaluate against zero sources."
                << exit(FatalError);
        }
    }

    // Initialise fvOptions before it is used by later residual updates.
    fvVectorMatrix initUEqn
    (
        fvm::div(phi_, U_)
      - fvOptions_(rho_, U_)
    );
    fvOptions_.constrain(initUEqn);

    const label nMomentModes =
        mesh_.time().controlDict().getOrDefault<label>("nAerosolModes", 0);
    const word momentPhase[3] = {"a", "l", "i"};
    for (label j = 0; j < nMomentModes; ++j)
    {
        for (label ph = 0; ph < 3; ++ph)
        {
            for (label q = 0; q < 2; ++q)
            {
                const word mState =
                    "Y_M" + Foam::name(q) + "_" + momentPhase[ph]
                  + "_mode" + Foam::name(j);
                momentNames_.append(mState);

                const dimensionSet mResDims =
                    mesh_.thisDb().lookupObject<volScalarField>(mState).dimensions()
                  / dimTime;

                momentRes_.append
                (
                    new volScalarField
                    (
                        IOobject
                        (
                            mState + "Res",
                            mesh_.time().timeName(),
                            mesh_,
                            IOobject::NO_READ,
                            IOobject::NO_WRITE
                        ),
                        mesh_,
                        dimensionedScalar(mState + "Res", mResDims, 0.0),
                        zeroGradientFvPatchField<scalar>::typeName
                    )
                );
            }
        }
    }

    if (momentSourceActive_)
    {
        if (momentNames_.size() == 0)
        {
            FatalErrorInFunction
                << "momentSourceActive = true requires nAerosolModes >= 1 "
                << "in controlDict."
                << exit(FatalError);
        }

        const Switch aerosolActiveSw =
            mesh_.time().controlDict().lookupOrDefault<Switch>(
                "aerosolActive", false);
        if (aerosolActiveSw)
        {
            FatalErrorInFunction
                << "momentSourceActive = true cannot be combined with "
                << "aerosolActive = true: the primal PBE instance already "
                << "owns the aerosol field names in the registry. The N1.2 "
                << "Layer-1 residual runs against PBE-off primals only."
                << exit(FatalError);
        }

        iH2O_ = composition_.species().find(word("H2O"));
        if (iH2O_ < 0)
        {
            FatalErrorInFunction
                << "momentSourceActive = true requires an H2O species in "
                << "thermophysicalProperties (vapour mole fraction Xv)."
                << exit(FatalError);
        }

        const label nModes = momentNames_.size() / 6;
        aerosolSrc_.reset(new aerosolMicrophysics(nModes, mesh_));

        if (aerosolSrc_->enableEvaporationSublimation())
        {
            FatalErrorInFunction
                << "momentSourceActive = true (Layer-1 growth shell) is "
                << "incompatible with enableEvaporationSublimation = true "
                << "in constant/aerosolModes: the evaporation deactivation "
                << "branch is deferred to Phase-8."
                << exit(FatalError);
        }
        aerosolSrc_->setFreezingEnabled(false);

        // Size the six per-phase moment lists first: PtrList::set goes
        // through the unchecked UPtrList::set (ptrs_[i]), so a set() on an
        // empty list is an out-of-bounds access (G-N1e switch-ON segfault).
        for (label li = 0; li < 6; ++li)
        {
            Ystar_[li].setSize(nModes);
        }

        // Per-moment pre-state reconstruction fields (unregistered: they
        // must never collide with the DB moment fields or a primal PBE
        // instance). mi = j*6 + ph*2 + q with the lib ref order
        // M0_a, M1_a, M0_l, M1_l, M0_i, M1_i.
        forAll(momentNames_, mi)
        {
            const word& mStateName = momentNames_[mi];
            const volScalarField& mState =
                mesh_.thisDb().lookupObject<volScalarField>(mStateName);

            Ystar_[mi % 6].set
            (
                mi / 6,
                new volScalarField
                (
                    IOobject
                    (
                        mStateName + "_yStar",
                        mesh_.time().timeName(),
                        mesh_,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE,
                        false
                    ),
                    mState
                )
            );
        }

        // Local gas-coupling sinks: computeGrowth accumulates into them,
        // so they must be residual-owned fields, never the restored DB
        // vaporSink/latentSource (state neutrality).
        XvRes_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "Xv_layer1",
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                mesh_,
                dimensionedScalar("Xv_layer1", dimless, 0.0)
            )
        );
        vaporSinkLocal_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "vaporSink_layer1",
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                mesh_,
                dimensionedScalar(
                    "vaporSink_layer1", vaporSink_.dimensions(), 0.0)
            )
        );
        latentSourceLocal_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "latentSource_layer1",
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                mesh_,
                dimensionedScalar(
                    "latentSource_layer1", latentSource_.dimensions(), 0.0)
            )
        );

        aerosolSrc_->setMomentFieldRefs(
            Ystar_[0], Ystar_[1], Ystar_[2],
            Ystar_[3], Ystar_[4], Ystar_[5]);
        aerosolSrc_->setCouplingFieldRefs(
            vaporSinkLocal_.ref(), latentSourceLocal_.ref());
    }
}

void DAResidualContrailFoam::clear()
{
    /*
    Description:
        Clear all members to avoid memory leak because we will initalize 
        multiple objects of DAResidual. Here we need to delete all members
        in the parent and child classes
    */    
    URes_.clear();
    pRes_.clear();
    TRes_.clear();
    phiRes_.clear();
    O2Res_.clear();
    CO2Res_.clear();
    H2ORes_.clear();
    forAll(momentRes_, mi)
    {
        momentRes_[mi].clear();
    }
    aerosolSrc_.clear();
    for (label li = 0; li < 6; ++li)
    {
        Ystar_[li].clear();
    }
    XvRes_.clear();
    vaporSinkLocal_.clear();
    latentSourceLocal_.clear();
}

void DAResidualContrailFoam::calcResiduals(const dictionary& options)
{
    /*
    Description:
        This is the function to compute residuals.
    
    Input:
        options.isPC: 1 means computing residuals for preconditioner matrix.
        This essentially use the first order scheme for div(phi,U), div(phi,e)

        p_, T_, U_, phi_, etc: State variables in OpenFOAM
    
    Output:
        URes_, pRes_, TRes_, phiRes_, etc: residual field variables
    */    
    const label isPC = options.getLabel("isPC");
    const word divUScheme = isPC ? word("div(pc)") : word("div(phi,U)");
    const word divHEScheme = isPC
        ? word("div(pc)")
        : (he_.name() == "h" ? word("div(phi,h)") : word("div(phi,e)"));

    // The standalone CASSANDRA case and first DAFoam milestone use the
    // non-transonic pressure branch.
    if (pimple_.transonic())
    {
        FatalErrorInFunction
            << "DAResidualContrailFoam does not support the transonic "
            << "pressure-residual branch yet."
            << exit(FatalError);
    }

    // Momentum residual: CASSANDRA UEqn.H with no PBE-related source terms.
    tmp<fvVectorMatrix> tUEqn
    (
        fvm::ddt(rho_, U_)
      + fvm::div(phi_, U_, divUScheme)
      + MRF_.DDt(rho_, U_)
      + turbulence_.divDevRhoReff(U_)
     ==
        fvOptions_(rho_, U_)
    );
    fvVectorMatrix& UEqn = tUEqn.ref();
    UEqn.relax(1.0);
    fvOptions_.constrain(UEqn);

    URes_ = (UEqn & U_) + fvc::grad(p_);
    normalizeResiduals(URes);

    // Match the standalone multivariate convection table for active species
    // and sensible enthalpy. N2 is derived and not an independent residual.
    multivariateSurfaceInterpolationScheme<scalar>::fieldTable fields;
    forAll(Y_, speciesI)
    {
        fields.add(Y_[speciesI]);
    }
    fields.add(he_);

    tmp<fv::convectionScheme<scalar>> mvConvection
    (
        fv::convectionScheme<scalar>::New
        (
            mesh_,
            fields,
            phi_,
            mesh_.divScheme("div(phi,Yi_h)")
        )
    );

    // In preconditioner mode use the established first-order PC scheme. In
    // normal residual mode, preserve CASSANDRA's multivariate discretisation.
    tmp<fvScalarMatrix> tO2Eqn
    (
        isPC
        ? tmp<fvScalarMatrix>
          (
              new fvScalarMatrix
              (
                  fvm::ddt(rho_, O2_)
                + fvm::div(phi_, O2_, "div(pc)")
                - fvm::laplacian(turbulence_.muEff()/Sc_, O2_)
               ==
                  fvOptions_(rho_, O2_)
              )
          )
        : tmp<fvScalarMatrix>
          (
              new fvScalarMatrix
              (
                  fvm::ddt(rho_, O2_)
                + mvConvection->fvmDiv(phi_, O2_)
                - fvm::laplacian(turbulence_.muEff()/Sc_, O2_)
               ==
                  fvOptions_(rho_, O2_)
              )
          )
    );
    fvScalarMatrix& O2Eqn = tO2Eqn.ref();
    O2Eqn.relax(1.0);
    fvOptions_.constrain(O2Eqn);
    O2Res_ = O2Eqn & O2_;
    normalizeResiduals(O2Res);

    tmp<fvScalarMatrix> tCO2Eqn
    (
        isPC
        ? tmp<fvScalarMatrix>
          (
              new fvScalarMatrix
              (
                  fvm::ddt(rho_, CO2_)
                + fvm::div(phi_, CO2_, "div(pc)")
                - fvm::laplacian(turbulence_.muEff()/Sc_, CO2_)
               ==
                  fvOptions_(rho_, CO2_)
              )
          )
        : tmp<fvScalarMatrix>
          (
              new fvScalarMatrix
              (
                  fvm::ddt(rho_, CO2_)
                + mvConvection->fvmDiv(phi_, CO2_)
                - fvm::laplacian(turbulence_.muEff()/Sc_, CO2_)
               ==
                  fvOptions_(rho_, CO2_)
              )
          )
    );
    fvScalarMatrix& CO2Eqn = tCO2Eqn.ref();
    CO2Eqn.relax(1.0);
    fvOptions_.constrain(CO2Eqn);
    CO2Res_ = CO2Eqn & CO2_;
    normalizeResiduals(CO2Res);

    tmp<fvScalarMatrix> tH2OEqn
    (
        isPC
        ? tmp<fvScalarMatrix>
          (
              new fvScalarMatrix
              (
                  fvm::ddt(rho_, H2O_)
                + fvm::div(phi_, H2O_, "div(pc)")
                - fvm::laplacian(turbulence_.muEff()/Sc_, H2O_)
               ==
                  fvOptions_(rho_, H2O_)
              )
          )
        : tmp<fvScalarMatrix>
          (
              new fvScalarMatrix
              (
                  fvm::ddt(rho_, H2O_)
                + mvConvection->fvmDiv(phi_, H2O_)
                - fvm::laplacian(turbulence_.muEff()/Sc_, H2O_)
               ==
                  fvOptions_(rho_, H2O_)
              )
          )
    );
    fvScalarMatrix& H2OEqn = tH2OEqn.ref();
    if (massCouplingActive_)
    {
        H2OEqn -= vaporSink_.oldTime();
    }
    H2OEqn.relax(1.0);
    fvOptions_.constrain(H2OEqn);
    H2ORes_ = H2OEqn & H2O_;
    normalizeResiduals(H2ORes);

    // CASSANDRA solveTransportStep.H (volumetric moment transport, commit
    // 7fe4752): ddt(Y) + div(phiGasVol, Y) - laplacian(Dmoment, Y)
    // == fvOptions(Y), with phiGasVol = phi/interpolate(rhoSafe) and
    // Dmoment = muEff/(rhoSafe*Sc). Must mirror momentTransportContrail.H.
    if (momentSourceActive_)
    {
        // N1.2 Layer-1 (R2): assemble the growth-only sources and fill
        // the Ystar = state - dt*S fixed-point reconstruction fields.
        updateLayer1Sources();
    }

    if (momentNames_.size() > 0)
    {
        const dimensionedScalar rhoFloorM
        (
            "rhoFloor",
            rho_.dimensions(),
            1.0e-12
        );
        const volScalarField rhoSafeM(max(rho_, rhoFloorM));
        const surfaceScalarField phiGasVolM(phi_/fvc::interpolate(rhoSafeM));
        const volScalarField DmomentM(turbulence_.muEff()/(rhoSafeM*Sc_));

        forAll(momentNames_, mi)
        {
            const word& mStateName = momentNames_[mi];
            volScalarField& mState = const_cast<volScalarField&>(
                mesh_.thisDb().lookupObject<volScalarField>(mStateName));

            tmp<fvScalarMatrix> tMEqn
            (
                isPC
                ? tmp<fvScalarMatrix>
                  (
                      new fvScalarMatrix
                      (
                          fvm::ddt(mState)
                        + fvm::div(phiGasVolM, mState, "div(pc)")
                        - fvm::laplacian(DmomentM, mState)
                       ==
                          fvOptions_(mState)
                      )
                  )
                : tmp<fvScalarMatrix>
                  (
                      new fvScalarMatrix
                      (
                          fvm::ddt(mState)
                        + fvm::div(phiGasVolM, mState, "div(phi,Y)")
                        - fvm::laplacian(DmomentM, mState)
                       ==
                          fvOptions_(mState)
                      )
                  )
            );
            fvScalarMatrix& MEqn = tMEqn.ref();
            MEqn.relax(1.0);
            fvOptions_.constrain(MEqn);
            if (momentSourceActive_)
            {
                // R2: transport residual evaluated at the pre-state
                // reconstruction (MEqn keeps mState.oldTime() = Y^{n-1};
                // moment divs are upwind/linear, so no field values are
                // embedded in the matrix coefficients).
                momentRes_[mi] = MEqn & Ystar_[mi % 6][mi / 6];
            }
            else
            {
                momentRes_[mi] = MEqn & mState;
            }

            if (!daOption_.getOption<wordList>("normalizeResiduals").found(
                    mStateName + "Res"))
            {
                forAll(momentRes_[mi], cellI)
                {
                    momentRes_[mi][cellI] *= mesh_.V()[cellI];
                }
            }
        }
    }

    // CASSANDRA hEqn_aero.H with the PBE heat source switch-gated
    // (heatCouplingActive) and read from the restored lagged field.
    K_ = 0.5*magSqr(U_);
    dpdt_ = fvc::ddt(p_);

    tmp<fvScalarMatrix> thEqn
    (
        isPC
        ? tmp<fvScalarMatrix>
          (
              new fvScalarMatrix
              (
                  fvm::ddt(rho_, he_)
                + fvm::div(phi_, he_, divHEScheme)
                + fvc::ddt(rho_, K_)
                + fvc::div(phi_, K_)
                + (he_.name() == "e"
                       ? fvc::div(
                           fvc::absolute(phi_/fvc::interpolate(rho_), U_),
                           p_,
                           "div(phiv,p)")
                       : -dpdt_)
                - fvm::laplacian(turbulence_.alphaEff(), he_)
               ==
                  fvOptions_(rho_, he_)
              )
          )
        : tmp<fvScalarMatrix>
          (
              new fvScalarMatrix
              (
                  fvm::ddt(rho_, he_)
                + mvConvection->fvmDiv(phi_, he_)
                + fvc::ddt(rho_, K_)
                + fvc::div(phi_, K_)
                + (he_.name() == "e"
                       ? fvc::div(
                           fvc::absolute(phi_/fvc::interpolate(rho_), U_),
                           p_,
                           "div(phiv,p)")
                       : -dpdt_)
                - fvm::laplacian(turbulence_.alphaEff(), he_)
               ==
                  fvOptions_(rho_, he_)
              )
          )
    );
    fvScalarMatrix& hEqn = thEqn.ref();

    if (heatCouplingActive_)
    {
        hEqn += latentSource_.oldTime();
    }

    if (MRF_.active())
    {
        // For now, omit this term; DAResidualTurboFoam also does not add an MRF term in the energy residual.
        // hEqn += fvc::div(MRF_.phi(), p_);
    }

    hEqn.relax(1.0);
    fvOptions_.constrain(hEqn);
    TRes_ = hEqn & he_;
    normalizeResiduals(TRes);

    // CASSANDRA pEqn.H non-transonic pressure and flux residuals.
    const volScalarField rAU(1.0/UEqn.A());
    const surfaceScalarField rhorAUf("rhorAUf", fvc::interpolate(rho_*rAU));
    const volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U_, p_));

    // Mirrors CASSANDRA pEqn.H: the ddtCorr term belongs to phiHbyA (MRF's
    // zeroFilter is the identity on the empty MRF zone list of contrailFoam).
    // At construction time the term is zero because the old-time fields have
    // not been stored yet.
    const surfaceScalarField phiHbyA
    (
        "phiHbyA",
        (
            fvc::flux(rho_*HbyA)
          + rhorAUf*fvc::ddtCorr(rho_, U_, phi_)
        )
    );

    constrainPressure(p_, rho_, U_, phiHbyA, rhorAUf, MRF_);

    fvScalarMatrix pEqn
    (
        fvm::ddt(psi_, p_)
      + fvc::div(phiHbyA)
      - fvm::laplacian(rhorAUf, p_)
     ==
        fvOptions_(psi_, p_, rho_.name())
    );

    if (massCouplingActive_)
    {
        pEqn -= vaporSink_.oldTime();
    }

    pRes_ = pEqn & p_;
    normalizeResiduals(pRes);

    phiRes_ = phiHbyA + pEqn.flux() - phi_;
    normalizePhiResiduals(phiRes);

    // Env-gated sub-term dump for the D4 P3 jump localization. When
    // D4_DEBUG_TERMS is set, write per-cell residual sub-terms so a python
    // probe can compare evaluations at W, W+eps, W-eps and identify which
    // term carries an eps-independent residual jump.
    if (getenv("D4_DEBUG_TERMS") != nullptr)
    {
        const char* tagC = getenv("D4_DEBUG_TERMS_TAG");
        const std::string tag(tagC != nullptr ? tagC : "run");
        const char* cellsC = getenv("D4_DEBUG_TERMS_CELLS");

        DynamicList<label> trackCells;
        if (cellsC != nullptr)
        {
            const std::string s(cellsC);
            size_t pos = 0;
            while (pos < s.size())
            {
                size_t comma = s.find(',', pos);
                if (comma == std::string::npos)
                {
                    comma = s.size();
                }
                trackCells.append(atoi(s.substr(pos, comma - pos).c_str()));
                pos = comma + 1;
            }
        }
        else
        {
            trackCells.append(1000);
        }

        const volScalarField alphaEffDump(turbulence_.alphaEff());
        const volScalarField nutDump(turbulence_.nut());
        const volScalarField alphatDump(turbulence_.alphat());
        const volScalarField muDump(thermo_.mu());
        const volVectorField gradPDump(fvc::grad(p_));
        const volScalarField ddtRhoKDump(fvc::ddt(rho_, K_));
        const volScalarField divPhiKDump(fvc::div(phi_, K_));
        const Field<scalar> UDiagDump(UEqn.A()());
        const Field<vector> USrcDump(UEqn.source());
        const Field<scalar> HDiagDump(hEqn.A()());
        const Field<scalar> HSrcDump(hEqn.source());
        const volScalarField& psiDump = thermo_.psi();

        std::ofstream ofs(("/tmp/d4_dbg/terms_" + tag + ".txt").c_str());
        ofs << std::setprecision(17);
        forAll(trackCells, i)
        {
            const label cellI = trackCells[i];
            ofs << "cell " << cellI
                << " URes " << URes_[cellI].x() << " " << URes_[cellI].y()
                << " " << URes_[cellI].z()
                << " TRes " << TRes_[cellI]
                << " U " << U_[cellI].x() << " " << U_[cellI].y() << " "
                << U_[cellI].z()
                << " T " << T_[cellI]
                << " p " << p_[cellI]
                << " he " << he_[cellI]
                << " K " << K_[cellI]
                << " rho " << rho_[cellI]
                << " psi " << psiDump[cellI]
                << " dpdt " << dpdt_[cellI]
                << " UDiag " << UDiagDump[cellI]
                << " USrc " << USrcDump[cellI].x() << " "
                << USrcDump[cellI].y() << " " << USrcDump[cellI].z()
                << " gradP " << gradPDump[cellI].x() << " "
                << gradPDump[cellI].y() << " " << gradPDump[cellI].z()
                << " alphaEff " << alphaEffDump[cellI]
                << " nut " << nutDump[cellI]
                << " alphat " << alphatDump[cellI]
                << " mu " << muDump[cellI]
                << " ddtRhoK " << ddtRhoKDump[cellI]
                << " divPhiK " << divPhiKDump[cellI]
                << " HDiag " << HDiagDump[cellI]
                << " HSrc " << HSrcDump[cellI]
                << " Y_inert " << Y_[inertIndex_][cellI]
                << "\n";
        }
        ofs.close();
    }
}

void DAResidualContrailFoam::updateIntermediateVariables()
{
    // Match the standalone CASSANDRA inert-species reconstruction. N2 is a
    // derived field and is not an independent DAFoam state.
    Y_[inertIndex_] = scalar(1) - O2_ - CO2_ - H2O_;
    Y_[inertIndex_].clamp_min(0);

    // Set the energy field from the independent pressure, temperature, and
    // multicomponent composition fields. The runtime thermo model then updates
    // psi, molecular transport, thermal transport, and temperature boundaries.
    he_ = thermo_.he(p_, T_);

    // hePsiThermo::correct() rewrites T from he
    // (hePsiThermo::calculate(): TCells[celli] = mixture_.THE(hCells[celli],
    // pCells[celli], TCells[celli]), and the same for the non-fixed patches
    // of T.boundaryField()). T is registered as a reverse-AD input state in
    // DASolver::registerStateVariableInput4AD, but the temperature residual
    // is the enthalpy equation (TRes_ = hEqn & he_), which reaches T only
    // through he_/rho/psi/mu: the reverse sweep therefore accumulates the
    // adjoint into the index he_ was built from, while
    // DASolver::assignStateGradient2Vec reads T[cellI].getGradient() on the
    // post-rewrite index -- which no residual depends on -- and returns
    // exactly zero for every T row of dRdW^T (measured: 9870/9870 zero rows
    // on the 9870-cell benchmark mesh, 9833 flagged rows on the full mesh).
    // Snapshot T while it still carries the registered index and put it back
    // after correct(), so the state and its tape index survive. THE() solves
    // HE(p, Tnew) = he starting from T = the value just used to build he, so
    // the converged result is bit-identical to T; the restore is therefore
    // numerically neutral and only repairs the tape index. psi/mu/alpha are
    // evaluated inside calculate() and are unaffected by the restore.
    const scalarField Tsnap(T_.primitiveField());
    const auto& TbIn = T_.boundaryField();
    List<scalarField> TsnapB(TbIn.size());
    forAll(TbIn, patchi)
    {
        TsnapB[patchi] = scalarField(TbIn[patchi]);
    }

    thermo_.correct();

    scalarField& TCells = T_.primitiveFieldRef();
    forAll(TCells, cellI)
    {
        TCells[cellI] = Tsnap[cellI];
    }
    auto& TbOut = T_.boundaryFieldRef();
    forAll(TbOut, patchi)
    {
        auto& pf = TbOut[patchi];
        const scalarField& snap = TsnapB[patchi];
        forAll(pf, facei)
        {
            pf[facei] = snap[facei];
        }
    }

    // psiReactionThermo returns rho from the current pressure and psi fields.
    rho_ = thermo_.rho();
    K_ = 0.5*magSqr(U_);
    dpdt_ = fvc::ddt(p_);
}

void DAResidualContrailFoam::correctBoundaryConditions()
{
    /* 
    Description:
        Update the boundary condition for all the states in the selected solver
    */    
    MRF_.correctBoundaryVelocity(U_);

    U_.correctBoundaryConditions();
    p_.correctBoundaryConditions();
    T_.correctBoundaryConditions();
    O2_.correctBoundaryConditions();
    CO2_.correctBoundaryConditions();
    H2O_.correctBoundaryConditions();

    forAll(momentNames_, mi)
    {
        const_cast<volScalarField&>(
            mesh_.thisDb().lookupObject<volScalarField>(momentNames_[mi])
        ).correctBoundaryConditions();
    }

    // Preserve the standalone algebraic reconstruction on boundaries as well;
    // do not independently correct N2 afterward because that can violate the
    // mass-fraction closure imposed here.
    Y_[inertIndex_] = scalar(1) - O2_ - CO2_ - H2O_;
    Y_[inertIndex_].clamp_min(0);
    Y_[inertIndex_].correctBoundaryConditions();
}

void DAResidualContrailFoam::calcPCMatWithFvMatrix(Mat)
{
    /* 
    Description:
        Calculate the diagonal block of the preconditioner matrix dRdWTPC using the fvMatrix
    */    
    FatalErrorInFunction
        << "DAResidualContrailFoam preconditioner assembly is not implemented yet."
        << exit(FatalError);
}

DAResidualContrailFoam::oldTimeSnap DAResidualContrailFoam::takeOldTimeSnapshot(
    const volScalarField& field) const
{
    oldTimeSnap snap;
    const volScalarField& f0 = field.oldTime();
    snap.internal = scalarField(f0.primitiveField());
    const auto& fb = f0.boundaryField();
    snap.boundary.setSize(fb.size());
    forAll(fb, patchi)
    {
        snap.boundary[patchi] = scalarField(fb[patchi]);
    }
    return snap;
}

void DAResidualContrailFoam::putBackOldTimeSnapshot(
    volScalarField& field,
    const oldTimeSnap& snap) const
{
    volScalarField& f0 = field.oldTime();
    scalarField& cells = f0.primitiveFieldRef();
    forAll(cells, cellI)
    {
        cells[cellI] = snap.internal[cellI];
    }
    auto& fb = f0.boundaryFieldRef();
    forAll(fb, patchi)
    {
        auto& pf = fb[patchi];
        const scalarField& snapB = snap.boundary[patchi];
        forAll(pf, facei)
        {
            pf[facei] = snapB[facei];
        }
    }
}

void DAResidualContrailFoam::reconstructDerivedOldTimeFields(
    const label oldTimeLevel)
{
    /*
    Description:
        Reconstruct the derived (non-registered) old-time fields so that
        the residual evaluation inside calcdRdWOldTPsiAD/getResiduals sees
        physically consistent old-time rho/he/psi/K and inert composition.
        The registered old-time states (p, T, U, phi, O2, CO2, H2O) are the
        independent inputs; everything else is derived from them here.
    */

    if (oldTimeLevel != 1)
    {
        FatalErrorInFunction
            << "DAResidualContrailFoam only supports oldTimeLevel = 1, got "
            << oldTimeLevel << exit(FatalError);
    }

    // Snapshot every current species field so the temporary mapping below
    // (which feeds the mixture thermo evaluations) can be undone bitwise.
    YCurrentSnaps_.setSize(Y_.size());
    forAll(Y_, i)
    {
        YCurrentSnaps_[i].internal = scalarField(Y_[i].primitiveField());
        const auto& yb = Y_[i].boundaryField();
        YCurrentSnaps_[i].boundary.setSize(yb.size());
        forAll(yb, patchi)
        {
            YCurrentSnaps_[i].boundary[patchi] = scalarField(yb[patchi]);
        }
    }

    // Snapshot the pre-reconstruction old-time storage of the five derived
    // fields so restoreDerivedOldTimeFields can put them back.
    rhoOldSnap_ = takeOldTimeSnapshot(rho_);
    heOldSnap_ = takeOldTimeSnapshot(he_);
    psiOldSnap_ = takeOldTimeSnapshot(psi_);
    KOldSnap_ = takeOldTimeSnapshot(K_);
    inertOldSnap_ = takeOldTimeSnapshot(Y_[inertIndex_]);

    // N2 old-time closure from the independent species, mirroring
    // updateIntermediateVariables for the current time.
    Y_[inertIndex_].oldTime() == scalar(1)
        - O2_.oldTime() - CO2_.oldTime() - H2O_.oldTime();
    Y_[inertIndex_].oldTime().clamp_min(0);

    // Map every species' current field to its old-time value so
    // cellMixture/patchFaceMixture evaluate at the old composition.
    forAll(Y_, i)
    {
        Y_[i] == Y_[i].oldTime();
    }

    // he_old = he(p_old, T_old) evaluated with the old composition.
    he_.oldTime() == thermo_.he(p_.oldTime(), T_.oldTime());

    // psi_old from the mixture equation of state at (p_old, T_old) with the
    // old composition (no public psi(p,T) field API; per-mixture only).
    {
        volScalarField& psiOld = psi_.oldTime();
        scalarField& psiCells = psiOld.primitiveFieldRef();
        const scalarField& p0Cells = p_.oldTime().primitiveField();
        const scalarField& T0Cells = T_.oldTime().primitiveField();
        forAll(psiCells, cellI)
        {
            psiCells[cellI] = mixturePtr_->cellMixture(cellI).psi(
                p0Cells[cellI], T0Cells[cellI]);
        }
        auto& psiB = psiOld.boundaryFieldRef();
        const auto& p0B = p_.oldTime().boundaryField();
        const auto& T0B = T_.oldTime().boundaryField();
        forAll(psiB, patchi)
        {
            auto& pf = psiB[patchi];
            const auto& p0p = p0B[patchi];
            const auto& T0p = T0B[patchi];
            forAll(pf, facei)
            {
                pf[facei] = mixturePtr_->patchFaceMixture(patchi, facei).psi(
                    p0p[facei], T0p[facei]);
            }
        }
    }

    // rho_old = p_old * psi_old (matches psiThermo::rho).
    rho_.oldTime() == p_.oldTime() * psi_.oldTime();

    // K_old = 0.5 |U_old|^2.
    K_.oldTime() == 0.5*magSqr(U_.oldTime());

    // Restore the current species fields bitwise.
    forAll(Y_, i)
    {
        scalarField& yCells = Y_[i].primitiveFieldRef();
        const scalarField& snap = YCurrentSnaps_[i].internal;
        forAll(yCells, cellI)
        {
            yCells[cellI] = snap[cellI];
        }
        auto& yb = Y_[i].boundaryFieldRef();
        const List<scalarField>& ybSnap = YCurrentSnaps_[i].boundary;
        forAll(yb, patchi)
        {
            auto& pf = yb[patchi];
            const scalarField& sb = ybSnap[patchi];
            forAll(pf, facei)
            {
                pf[facei] = sb[facei];
            }
        }
    }

    reconstructActive_ = true;
}

void DAResidualContrailFoam::restoreDerivedOldTimeFields()
{
    if (!reconstructActive_)
    {
        return;
    }

    putBackOldTimeSnapshot(rho_, rhoOldSnap_);
    putBackOldTimeSnapshot(he_, heOldSnap_);
    putBackOldTimeSnapshot(psi_, psiOldSnap_);
    putBackOldTimeSnapshot(K_, KOldSnap_);
    putBackOldTimeSnapshot(Y_[inertIndex_], inertOldSnap_);

    reconstructActive_ = false;
}

void DAResidualContrailFoam::computeXvField()
{
    /*
    Description:
        Vapour mole fraction Xv from the current species states, mirroring
        CASSANDRA computeSaturationRatios.H (arithmetic and clamps) but
        without the saturation ratios: the growth kernels only need Xv.
    */
    const scalar Wv = composition_.W(iH2O_);
    volScalarField& Xv = XvRes_.ref();

    forAll(Xv, cellI)
    {
        scalar denom = 0.0;
        forAll(Y_, k)
        {
            denom += Y_[k][cellI]/composition_.W(k);
        }

        scalar XvCell = 0.0;
        if (denom > SMALL)
        {
            XvCell = (Y_[iH2O_][cellI]/Wv)/denom;
            XvCell = max(min(XvCell, scalar(1.0)), scalar(0.0));
        }
        Xv[cellI] = XvCell;
    }
}

void DAResidualContrailFoam::updateLayer1Sources()
{
    /*
    Description:
        N1.2 Layer-1 source block, R2 convention: reconstruct the
        pre-source state Ystar = state - dt*S(Ystar) by fixed point, then
        the moment residual evaluates the transport operator at Ystar.
        The growth-only aerosol instance (freezing off, activation never
        called, local coupling dummies) writes S through its own fields;
        the DB moment states are read only.

        The iteration count is a compile-time constant (8): the double
        and AD builds then take structurally identical paths, so G-N1e
        cannot see a data-dependent branch divergence. With dt = 1e-5 s
        and growth timescales tau_g ~ ms, the contraction is
        dt/tau_g ~ 0.01, so 0.01^8 = 1e-16 truncation.
    */
    const scalar dt = mesh_.time().deltaTValue();

    computeXvField();

    // Seed the reconstruction from the current states and cache the
    // state pointers for the iteration updates.
    const label nMom = momentNames_.size();
    List<const volScalarField*> stPtrs(nMom);
    forAll(momentNames_, mi)
    {
        stPtrs[mi] = &mesh_.thisDb().lookupObject<volScalarField>(
            momentNames_[mi]);
        Ystar_[mi % 6][mi / 6] = *stPtrs[mi];
    }

    const PtrList<volScalarField>* Slist[6] = {
        &aerosolSrc_->S_M0_a(), &aerosolSrc_->S_M1_a(),
        &aerosolSrc_->S_M0_l(), &aerosolSrc_->S_M1_l(),
        &aerosolSrc_->S_M0_i(), &aerosolSrc_->S_M1_i()
    };

    for (label iter = 0; iter < 8; ++iter)
    {
        aerosolSrc_->resetSources();
        aerosolSrc_->computeGrowth(T_, p_, XvRes_.ref(), dt);

        for (label li = 0; li < 6; ++li)
        {
            for (label j = 0; j < Ystar_[li].size(); ++j)
            {
                volScalarField& ys = Ystar_[li][j];
                const volScalarField& st = *stPtrs[j * 6 + li];
                const volScalarField& Sj = (*Slist[li])[j];
                forAll(ys, cellI)
                {
                    ys[cellI] = st[cellI] - dt*Sj[cellI];
                }
            }
        }
    }
}

} // End namespace Foam

// ************************************************************************* //
