// Reference setup for DAContrailFoam
// This file is included at the start of solvePrimal() to provide local references

// Basic DAFoam references
fvMesh& mesh = meshPtr_();
Time& runTime = runTimePtr_();
pimpleControlDF& pimple = pimplePtr_();

// Thermodynamics (p and T are owned and registered by the thermo)
psiReactionThermo& thermo = pThermoPtr_();
volScalarField& p = thermo.p();
volScalarField& psi = const_cast<volScalarField&>(mesh.thisDb().lookupObject<volScalarField>("thermo:psi"));
basicSpecieMixture& composition = const_cast<basicSpecieMixture&>(thermo.composition());
PtrList<volScalarField>& Y = composition.Y();
const label inertIndex = composition.species().find(thermo.get<word>("inertSpecie"));

// Dereference flow fields
volScalarField& rho = *rhoPtr_;
volVectorField& U = *UPtr_;
surfaceScalarField& phi = *phiPtr_;
volScalarField& K = *KPtr_;
volScalarField& dpdt = *dpdtPtr_;

// Aerosol moment fields (six owning per-phase lists, canonical order
// Y_M{0,1}_{a,l,i} matching CASSANDRA createFields.H)
PtrList<volScalarField>& Y_M0_a = Y_M0_aPtr_();
PtrList<volScalarField>& Y_M1_a = Y_M1_aPtr_();
PtrList<volScalarField>& Y_M0_l = Y_M0_lPtr_();
PtrList<volScalarField>& Y_M1_l = Y_M1_lPtr_();
PtrList<volScalarField>& Y_M0_i = Y_M0_iPtr_();
PtrList<volScalarField>& Y_M1_i = Y_M1_iPtr_();

// Gas-phase coupling and saturation fields (Prompt 17 PBE step)
volScalarField& vaporSink = vaporSinkPtr_();
volScalarField& latentSource = latentSourcePtr_();
volScalarField& Xv_local = Xv_localPtr_();
volScalarField& pv_local = pv_localPtr_();
volScalarField& Sw_local = Sw_localPtr_();
volScalarField& Si_local = Si_localPtr_();

// Water vapour species index for the H2O mass-coupling source (-1 = absent)
const label iH2O = composition.species().find("H2O");

// Turbulence
compressible::turbulenceModel& turbulence = *turbulencePtr_;

// Constants
scalar Sc = 0.7;

// Options
fv::options& fvOptions = fv::options::New(mesh);

// MRF
IOMRFZoneListDF& MRF = const_cast<IOMRFZoneListDF&>(mesh.thisDb().lookupObject<IOMRFZoneListDF>("MRFProperties"));

// Multivariate Convection Setup
multivariateSurfaceInterpolationScheme<scalar>::fieldTable fields;
forAll(Y, speciesI)
{
    fields.add(Y[speciesI]);
}
fields.add(thermo.he());

tmp<fv::convectionScheme<scalar>> mvConvection =
    fv::convectionScheme<scalar>::New(
        mesh,
        fields,
        phi,
        mesh.divScheme("div(phi,Yi_h)")
    );
