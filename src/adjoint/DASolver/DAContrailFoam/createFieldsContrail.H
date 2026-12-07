// Field creation for DAContrailFoam
// This file is included in DAContrailFoam::initSolver()
// Mirrors CASSANDRA contrailFoam/createFields.H (Prompt 17: PBE-capable,
// flag-gated) with the DAFoam ownership pattern of
// DARhoPimpleFoam/createFieldsRhoPimple.H

// 1. Thermodynamic model: creates and registers p, T, psi and the species Y
pThermoPtr_.reset(psiReactionThermo::New(mesh));
psiReactionThermo& thermo = pThermoPtr_();
thermo.validate(args.executable(), "h", "e");

// Inert specie validation (CASSANDRA createFields.H)
basicSpecieMixture& composition = thermo.composition();
const word inertSpecie(thermo.get<word>("inertSpecie"));
if (!composition.species().found(inertSpecie))
{
    FatalIOErrorIn(args.executable().c_str(), thermo)
        << "Inert specie " << inertSpecie
        << " not found in available species "
        << composition.species()
        << exit(FatalIOError);
}

volScalarField& p = thermo.p();

// 2. Primary flow fields
rhoPtr_.reset(new volScalarField(
    IOobject(
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE),
    thermo.rho()));
volScalarField& rho = rhoPtr_();

UPtr_.reset(new volVectorField(
    IOobject(
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE),
    mesh));
volVectorField& U = UPtr_();

#include "compressibleCreatePhiPython.H"

mesh.setFluxRequired(p.name());

// 3. Pressure control (CASSANDRA createFields.H)
pressureControlPtr_.reset(new pressureControl(p, rho, pimple.dict(), false));

// 4. Compressible turbulence model (registers alphat/nut etc.)
Info << "Creating turbulence model" << nl << endl;
turbulencePtr_.reset(compressible::turbulenceModel::New(rho, U, phi, thermo));

// 5. Derived fields
dpdtPtr_.reset(new volScalarField(
    IOobject(
        "dpdt",
        runTime.timeName(),
        mesh),
    mesh,
    dimensionedScalar("dpdt", p.dimensions()/dimTime, 0.0)));

KPtr_.reset(new volScalarField("K", 0.5*magSqr(U)));

// 6. MRF zone list (registers MRFProperties; reads the dict only if present)
MRFPtr_.reset(new IOMRFZoneListDF(mesh));

// 7. Aerosol/PBE controls and moment fields (Prompt 16 transport states,
// Prompt 17 PBE sources). DA defaults are false so every existing case
// keeps bitwise P16 behaviour without dict changes; CASSANDRA
// readAerosolControls.H defaults are true.
nMomentModes_ = runTime.controlDict().getOrDefault<label>("nAerosolModes", 0);
aerosolActive_ =
    runTime.controlDict().lookupOrDefault<Switch>("aerosolActive", false);
massCouplingActive_ =
    runTime.controlDict().lookupOrDefault<Switch>("massCouplingActive", false);
heatCouplingActive_ =
    runTime.controlDict().lookupOrDefault<Switch>("heatCouplingActive", false);
Info << "DA aerosol controls: "
     << "aerosolActive=" << aerosolActive_
     << ", massCouplingActive=" << massCouplingActive_
     << ", heatCouplingActive=" << heatCouplingActive_
     << nl << endl;

// Only the nonInertial branch of CASSANDRA solveTransportStep.H is ported;
// reject the unsupported lowStokes model up front.
const word aerosolTransportModel
(
    runTime.controlDict().lookupOrDefault<word>(
        "aerosolTransportModel", "nonInertial")
);
if (aerosolTransportModel != "nonInertial")
{
    FatalErrorInFunction
        << "DAContrailFoam only supports aerosolTransportModel = "
        << "nonInertial, got " << aerosolTransportModel
        << exit(FatalError);
}

Y_M0_aPtr_.reset(new PtrList<volScalarField>(nMomentModes_));
Y_M1_aPtr_.reset(new PtrList<volScalarField>(nMomentModes_));
Y_M0_lPtr_.reset(new PtrList<volScalarField>(nMomentModes_));
Y_M1_lPtr_.reset(new PtrList<volScalarField>(nMomentModes_));
Y_M0_iPtr_.reset(new PtrList<volScalarField>(nMomentModes_));
Y_M1_iPtr_.reset(new PtrList<volScalarField>(nMomentModes_));

const word momentPhase[3] = {"a", "l", "i"};
PtrList<volScalarField>* phaseLists[6] = {
    &Y_M0_aPtr_(), &Y_M1_aPtr_(),
    &Y_M0_lPtr_(), &Y_M1_lPtr_(),
    &Y_M0_iPtr_(), &Y_M1_iPtr_()
};
for (label j = 0; j < nMomentModes_; ++j)
{
    const word jName = "mode" + Foam::name(j);
    for (label momentIdx = 0; momentIdx < 6; ++momentIdx)
    {
        const label q = momentIdx % 2;
        const word mName =
            "Y_M" + Foam::name(q) + "_" + momentPhase[momentIdx/2]
            + "_" + jName;
        const dimensionedScalar mZero
        (
            "zero",
            q == 0 ? dimensionSet(0,-3,0,0,0,0,0) : dimless,
            0.0
        );
        phaseLists[momentIdx]->set
        (
            j,
            new volScalarField
            (
                IOobject
                (
                    mName,
                    runTime.timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                mZero
            )
        );
    }
}

// 8. Gas-phase coupling and saturation fields (CASSANDRA createFields.H:
// vaporSink/latentSource are NO_READ time-lagged PBE sources: zero for the
// first step after a restart; Xv/pv/Sw/Si are PBE diagnostics)
vaporSinkPtr_.reset(new volScalarField(
    IOobject(
        "vaporSink",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("vaporSink", dimDensity/dimTime, 0.0)));

latentSourcePtr_.reset(new volScalarField(
    IOobject(
        "latentSource",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("latentSource", dimEnergy/dimVolume/dimTime, 0.0)));

Xv_localPtr_.reset(new volScalarField(
    IOobject(
        "Xv_local",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("zero", dimless, 0.0)));

pv_localPtr_.reset(new volScalarField(
    IOobject(
        "pv_local",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("zero", dimPressure, 0.0)));

Sw_localPtr_.reset(new volScalarField(
    IOobject(
        "Sw_local",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("one", dimless, 1.0)));

Si_localPtr_.reset(new volScalarField(
    IOobject(
        "Si_local",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("one", dimless, 1.0)));

// 9. Aerosol microphysics (PBE) model; double-only, constructed only when
// aerosolActive (the lib MUST_READs constant/aerosolModes). AD builds have
// no PBE support: aerosolActive is rejected at runtime below.
#if !defined(CODI_ADF) && !defined(CODI_ADR)
if (aerosolActive_)
{
    Info << "Initializing " << nMomentModes_ << " aerosol modes\n" << endl;
    aerosolMicrophysicsPtr_.reset(
        new aerosolMicrophysics(nMomentModes_, mesh));
    aerosolMicrophysicsPtr_().setMomentFieldRefs(
        Y_M0_aPtr_(), Y_M1_aPtr_(),
        Y_M0_lPtr_(), Y_M1_lPtr_(),
        Y_M0_iPtr_(), Y_M1_iPtr_());
    aerosolMicrophysicsPtr_().setCouplingFieldRefs(
        vaporSinkPtr_(), latentSourcePtr_());
}
#else
if (aerosolActive_)
{
    FatalErrorInFunction
        << "aerosolActive = true is not supported in AD builds: "
        << "the PBE step is double-only and no PBE adjoint exists."
        << exit(FatalError);
}
#endif
