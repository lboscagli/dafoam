/*---------------------------------------------------------------------------*\

    DAFoam  : Discrete Adjoint with OpenFOAM
    Version : v5

\*---------------------------------------------------------------------------*/

#include "DADynamicKEqn.H"
#include "bound.H"
#include "fvOptions.H"

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <string>

namespace Foam
{

defineTypeNameAndDebug(DADynamicKEqn, 0);
addToRunTimeSelectionTable(DATurbulenceModel, DADynamicKEqn, dictionary);

// D4_DEBUG_TERMS call counter for the nut/Ck dump (see correctNut below).
static label d4NutCallNo = 0;

namespace
{
// Parse the D4_DEBUG_TERMS_CELLS env list (shared with DAResidualContrailFoam).
DynamicList<label> d4NutTrackCells()
{
    DynamicList<label> trackCells;
    const char* cellsC = getenv("D4_DEBUG_TERMS_CELLS");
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
    return trackCells;
}

std::string d4NutTag()
{
    const char* tagC = getenv("D4_DEBUG_TERMS_TAG");
    return std::string(tagC != nullptr ? tagC : "run");
}
} // end anonymous namespace

volScalarField DADynamicKEqn::Ck(
    const volSymmTensorField& D,
    const volScalarField& KK) const
{
    const volSymmTensorField LL
    (
        simpleFilter_(dev(filter_(sqr(U_)) - sqr(filter_(U_))))
    );

    const volSymmTensorField MM
    (
        simpleFilter_
        (
            -2.0*delta_
           *sqrt(max(KK, dimensionedScalar(KK.dimensions(), Zero)))
           *filter_(D)
        )
    );

    const volScalarField num
    (
        simpleFilter_(0.5*(LL && MM))
    );

    const volScalarField den
    (
        simpleFilter_(magSqr(MM))
      + dimensionedScalar("small", sqr(MM.dimensions()), VSMALL)
    );

    const volScalarField CkField(num/den);

    if (getenv("D4_DEBUG_TERMS") != nullptr)
    {
        const DynamicList<label> trackCells(d4NutTrackCells());
        std::ofstream ofs
        (
            ("/tmp/d4_dbg/nut_" + d4NutTag() + ".txt").c_str(),
            std::ios::app
        );
        ofs << std::setprecision(17);
        forAll(trackCells, i)
        {
            const label cellI = trackCells[i];
            ofs << "call " << d4NutCallNo
                << " cell " << cellI
                << " num " << num[cellI]
                << " den " << den[cellI]
                << " CkField " << CkField[cellI]
                << " LLxx " << LL[cellI].xx()
                << " LLyy " << LL[cellI].yy()
                << " LLzz " << LL[cellI].zz()
                << " LLxy " << LL[cellI].xy()
                << " LLxz " << LL[cellI].xz()
                << " LLyz " << LL[cellI].yz()
                << " MMxx " << MM[cellI].xx()
                << " MMyy " << MM[cellI].yy()
                << " MMzz " << MM[cellI].zz()
                << " MMxy " << MM[cellI].xy()
                << " MMxz " << MM[cellI].xz()
                << " MMyz " << MM[cellI].yz()
                << "\n";
        }
    }

    tmp<volScalarField> tfld = 0.5*(mag(CkField) + CkField);
    return tfld();
}

volScalarField DADynamicKEqn::Ce(
    const volSymmTensorField& D,
    const volScalarField& KK) const
{
    const volScalarField CeField
    (
        simpleFilter_
        (
            nuEff()*(filter_(magSqr(D)) - magSqr(filter_(D)))
        )
       /simpleFilter_(pow(KK, 1.5)/(2.0*delta_))
    );

    tmp<volScalarField> tfld = 0.5*(mag(CeField) + CeField);
    return tfld();
}

volScalarField DADynamicKEqn::Ce() const
{
    const volSymmTensorField D(devSymm(fvc::grad(U_)));

    volScalarField KK
    (
        0.5*(filter_(magSqr(U_)) - magSqr(filter_(U_)))
    );
    KK.clamp_min(SMALL);

    return Ce(D, KK);
}

void DADynamicKEqn::correctNut(
    const volSymmTensorField& D,
    const volScalarField& KK)
{
    d4NutCallNo++;

    // Matches OpenFOAM v2506 dynamicKEqn::correctNut().
    nut_ = Ck(D, KK)*sqrt(k_)*delta_;
    nut_.correctBoundaryConditions();

    fv::options::New(mesh_).correct(nut_);

    // DATurbulenceModel::correctAlphat must use the OpenFOAM-compatible LES
    // default Prt = 1.0 when the LES dictionary omits Prt.
    this->correctAlphat();

    if (getenv("D4_DEBUG_TERMS") != nullptr)
    {
        const DynamicList<label> trackCells(d4NutTrackCells());
        std::ofstream ofs
        (
            ("/tmp/d4_dbg/nut_" + d4NutTag() + ".txt").c_str(),
            std::ios::app
        );
        ofs << std::setprecision(17);

        if (d4NutCallNo == 1)
        {
            // One-time U patch header: type, patchInternal, patch value.
            forAll(U_.boundaryField(), patchI)
            {
                const fvPatchField<vector>& pf = U_.boundaryField()[patchI];
                ofs << "patch " << patchI
                    << " name " << pf.patch().name()
                    << " type " << pf.type()
                    << " nFaces " << pf.size();
                if (pf.size() > 0)
                {
                    const Field<vector> pI(pf.patchInternalField());
                    const vector& pV = pf[0];
                    ofs << " pI " << pI[0].x() << " " << pI[0].y() << " " << pI[0].z()
                        << " pV " << pV.x() << " " << pV.y() << " " << pV.z();
                }
                ofs << "\n";
            }
        }

        forAll(trackCells, i)
        {
            const label cellI = trackCells[i];
            ofs << "call " << d4NutCallNo
                << " cell " << cellI
                << " Ux " << U_[cellI].x()
                << " Uy " << U_[cellI].y()
                << " Uz " << U_[cellI].z()
                << " KK " << KK[cellI]
                << " k " << k_[cellI]
                << " delta " << delta_[cellI]
                << " Dxx " << D[cellI].xx()
                << " Dyy " << D[cellI].yy()
                << " Dzz " << D[cellI].zz()
                << " Dxy " << D[cellI].xy()
                << " Dxz " << D[cellI].xz()
                << " Dyz " << D[cellI].yz()
                << " nut " << nut_[cellI]
                << "\n";
        }
    }
}

tmp<fvScalarMatrix> DADynamicKEqn::kSource() const
{
    return tmp<fvScalarMatrix>::New
    (
        k_,
        dimVolume*this->rhoDimensions()*k_.dimensions()/dimTime
    );
}

DADynamicKEqn::DADynamicKEqn(
    const word modelType,
    const fvMesh& mesh,
    const DAOption& daOption)
    : DATurbulenceModel(modelType, mesh, daOption),
      k_(const_cast<volScalarField&>(
          mesh.thisDb().lookupObject<volScalarField>("k"))),
      kRes_
      (
          IOobject
          (
              "kRes",
              mesh.time().timeName(),
              mesh,
              IOobject::NO_READ,
              IOobject::NO_WRITE
          ),
          mesh,
          dimensionedScalar("kRes", dimless, 0.0),
          zeroGradientFvPatchField<scalar>::typeName
      ),
      lesModel_(refCast<const compressible::LESModel>(
          mesh.thisDb().lookupObject<compressible::turbulenceModel>(
              compressible::turbulenceModel::propertiesName))),
      delta_(lesModel_.delta()),
      simpleFilter_(mesh),
      filterPtr_(
        LESfilter::New
        (
            mesh,
            turbDict_.subDict("LES").subDict("dynamicKEqnCoeffs")
        )
      ),
      filter_(filterPtr_())
{
    if (turbModelType_ != "compressible")
    {
        FatalErrorInFunction
            << "DADynamicKEqn currently supports compressible LES only."
            << exit(FatalError);
    }

    kRes_.dimensions().reset(
        rhoDimensions()*k_.dimensions()/dimTime
    );
}

void DADynamicKEqn::correctModelStates(wordList& modelStates) const
{
    forAll(modelStates, idxI)
    {
        if (modelStates[idxI] == "nut")
        {
            modelStates[idxI] = "k";
        }
    }
}

void DADynamicKEqn::correctNut()
{
    const volScalarField KK
    (
        0.5*(filter_(magSqr(U_)) - magSqr(filter_(U_)))
    );

    correctNut(symm(fvc::grad(U_)), KK);
}

void DADynamicKEqn::correctBoundaryConditions()
{
    k_.correctBoundaryConditions();
    this->correctNut();
}

void DADynamicKEqn::updateIntermediateVariables()
{
    this->correctNut();
}

void DADynamicKEqn::correctStateResidualModelCon(
    List<List<word>>& stateCon) const
{
    forAll(stateCon, idxI)
    {
        forAll(stateCon[idxI], idxJ)
        {
            if (stateCon[idxI][idxJ] == "nut")
            {
                stateCon[idxI][idxJ] = "k";
            }
        }
    }
}

void DADynamicKEqn::addModelResidualCon(
    HashTable<List<List<word>>>& allCon) const
{
    const word pName = mesh_.thisDb().foundObject<volScalarField>("p")
        ? word("p")
        : word("p_rgh");

    // D4 P3: nut is recomputed from U inside every residual evaluation
    // (updateIntermediateVariables -> correctNut -> Ck filter chain), giving
    // kRes smooth U edges out to 5 hops (G/Ce/laplacian-nuEff). lv3-5 {"U"}
    // restores the pattern entries confirmed by single-state FD sweeps.
    allCon.set(
        "kRes",
        {
            {"U", "T", pName, "k", "phi"}, // lv0
            {"U", "T", pName, "k"}, // lv1
            {"U", "T", pName, "k"}, // lv2
            {"U"}, // lv3: nut(U) chain
            {"U"}, // lv4: nut(U) chain
            {"U"} // lv5: nuEff-at-faces nut(U) chain
        }
    );
}

void DADynamicKEqn::correct(label printToScreen)
{
    solveTurbState_ = 1;

    dictionary options;
    options.set("printToScreen", printToScreen);
    this->calcResiduals(options);

    solveTurbState_ = 0;
}

void DADynamicKEqn::calcResiduals(const dictionary& options)
{
    word divKScheme = "div(phi,k)";
    label isPC = 0;
    const label printToScreen = options.lookupOrDefault<label>("printToScreen", 0);

    if (!solveTurbState_)
    {
        isPC = options.getLabel("isPC");
        if (isPC)
        {
            divKScheme = "div(pc)";
        }
    }

    // Use the copy constructor for compressible rho so the reconstructed
    // old-time storage (field0Ptr_) is carried into fvm::ddt(phase_, rho, k_);
    // the tmp constructor from this->rho() would drop it.
    const volScalarField rho
    (
        turbModelType_ == "compressible"
     ? volScalarField(
           mesh_.thisDb().lookupObject<volScalarField>("rho"))
     : volScalarField(this->rho())
    );

    const volScalarField divU
    (
        fvc::div(fvc::absolute(phi_/fvc::interpolate(rho), U_))
    );

    tmp<volTensorField> tgradU(fvc::grad(U_));
    const volSymmTensorField D(devSymm(tgradU()));
    const volScalarField G(2.0*nut_*(tgradU() && D));
    tgradU.clear();

    volScalarField KK
    (
        0.5*(filter_(magSqr(U_)) - magSqr(filter_(U_)))
    );
    KK.clamp_min(SMALL);

    fv::options& fvOptions(fv::options::New(mesh_));

    tmp<fvScalarMatrix> tkEqn
    (
        fvm::ddt(phase_, rho, k_)
      + fvm::div(phaseRhoPhi_, k_, divKScheme)
      - fvm::laplacian(phase_*rho*nuEff(), k_)
     ==
        phase_*rho*G
      - fvm::SuSp((2.0/3.0)*phase_*rho*divU, k_)
      - fvm::Sp(Ce(D, KK)*phase_*rho*sqrt(k_)/delta_, k_)
      + kSource()
      + fvOptions(phase_, rho, k_)
    );

    fvScalarMatrix& kEqn = tkEqn.ref();
    kEqn.relax();
    fvOptions.constrain(kEqn);

    if (solveTurbState_)
    {
        SolverPerformance<scalar> solverK = solve(kEqn);
        DAUtility::primalResidualControl(
            solverK, printToScreen, "k", daGlobalVar_.primalMaxRes
        );

        fvOptions.correct(k_);
        bound(k_, kMin_);
        correctNut(D, KK);
    }
    else
    {
        kRes_ = kEqn & k_;
        normalizeResiduals(kRes);
    }
}

} // End namespace Foam

// ************************************************************************* //
