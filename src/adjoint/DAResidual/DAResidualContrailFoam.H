/*---------------------------------------------------------------------------*\

    DAFoam  : Discrete Adjoint with OpenFOAM
    Version : v5

    Description:
        Residual class for the reduced, PBE-disabled, multicomponent
        gas-phase DAContrailFoam solver.

\*---------------------------------------------------------------------------*/

#ifndef DAResidualContrailFoam_H
#define DAResidualContrailFoam_H

#include "DAResidual.H"
#include "addToRunTimeSelectionTable.H"
#include "psiReactionThermo.H"
#include "pimpleControl.H"
#include "multivariateSurfaceInterpolationScheme.H"
#include "constrainPressure.H"
#include "pressureControl.H"
#include "fvOptions.H"
#include "turbulentFluidThermoModel.H"
#include "IOMRFZoneListDF.H"
#include "multiComponentMixture.H"
#include "specie.H"
#include "perfectGas.H"
#include "janafThermo.H"
#include "thermo.H"
#include "sensibleEnthalpy.H"
#include "sutherlandTransport.H"
#include "Switch.H"
#include "aerosolMicrophysics.H"

namespace Foam
{

// Matches thermoPhysicsTypes.H gasHThermoPhysics without pulling in the
// tabulatedTransport header chain (needs a lnInclude path we do not add).
typedef sutherlandTransport<
    species::thermo<
        janafThermo<perfectGas<specie>>,
        sensibleEnthalpy
    >
> contrailGasHThermoPhysics;

class DAResidualContrailFoam
    : public DAResidual
{
protected:
    // Independent DAFoam flow states and residual fields
    volVectorField& U_;
    volVectorField URes_;

    volScalarField& p_;
    volScalarField pRes_;

    volScalarField& T_;
    volScalarField TRes_;

    surfaceScalarField& phi_;
    surfaceScalarField phiRes_;

    // Independent active-species states and residual fields.
    // N2 is reconstructed as the inert species and is not independent.
    volScalarField& O2_;
    volScalarField O2Res_;

    volScalarField& CO2_;
    volScalarField CO2Res_;

    volScalarField& H2O_;
    volScalarField H2ORes_;

    // Aerosol moment states (6 per mode) and their residual fields
    wordList momentNames_;
    PtrList<volScalarField> momentRes_;

    // Time-lagged PBE coupling sources and their controlDict switches. The
    // sources are restored via unsteadyAdjoint.additionalOldTime and are
    // consumed only when the matching switch is true.
    Switch massCouplingActive_;
    Switch heatCouplingActive_;
    const volScalarField& vaporSink_;
    const volScalarField& latentSource_;

    // Layer-1 PBE source block (N1.2, R2 convention): when
    // momentSourceActive is true, each moment residual is evaluated at the
    // pre-state reconstruction Ystar = state - dt*S(Ystar) (fixed point),
    // with S assembled by a residual-owned growth-only aerosol instance.
    Switch momentSourceActive_;
    autoPtr<aerosolMicrophysics> aerosolSrc_;
    // Ystar lists in lib ref order: M0_a, M1_a, M0_l, M1_l, M0_i, M1_i
    // (index ph*2+q; mode j at [j]), matching momentNames_ layout
    // mi = j*6 + ph*2 + q.
    PtrList<volScalarField> Ystar_[6];
    autoPtr<volScalarField> XvRes_;
    autoPtr<volScalarField> vaporSinkLocal_;
    autoPtr<volScalarField> latentSourceLocal_;
    label iH2O_;

    // Actual OpenFOAM multicomponent thermodynamic model and composition.
    psiReactionThermo& thermo_;
    basicSpecieMixture& composition_;
    PtrList<volScalarField>& Y_;

    // Derived thermodynamic and flow fields.
    volScalarField& he_;
    volScalarField& rho_;
    volScalarField& alphat_;
    volScalarField& psi_;
    volScalarField& dpdt_;
    volScalarField& K_;

    // Turbulence-model interface. The selected dynamicKEqn model owns k/kRes.
    DATurbulenceModel& daTurb_;

    // Actual OpenFOAM turbulence model used by the CASSANDRA equations.
    compressible::turbulenceModel& turbulence_;

    // Configured finite-volume options.
    fv::options& fvOptions_;

    // DAFoam differentiable MRF wrapper.
    IOMRFZoneListDF& MRF_;

    // Pressure-correction control used for residual evaluation.
    pimpleControl pimple_;

    // Inert-species reconstruction and CASSANDRA species diffusivity.
    word inertSpecie_;
    label inertIndex_;
    dimensionedScalar Sc_;

    // Typed multiComponentMixture view of composition_ for per-mixture
    // equation-of-state evaluations at reconstructed old times.
    typedef multiComponentMixture<contrailGasHThermoPhysics> reactionMixtureType;
    reactionMixtureType* mixturePtr_;

    // Snapshot of one derived field's oldTime storage (internal + boundary).
    struct oldTimeSnap
    {
        scalarField internal;
        List<scalarField> boundary;
    };

    // Snapshot of one field's current storage (internal + boundary).
    struct fieldSnap
    {
        scalarField internal;
        List<scalarField> boundary;
    };

    // Snapshots taken by reconstructDerivedOldTimeFields and consumed by
    // restoreDerivedOldTimeFields.
    oldTimeSnap rhoOldSnap_;
    oldTimeSnap heOldSnap_;
    oldTimeSnap psiOldSnap_;
    oldTimeSnap KOldSnap_;
    oldTimeSnap inertOldSnap_;
    List<fieldSnap> YCurrentSnaps_;
    bool reconstructActive_;

    oldTimeSnap takeOldTimeSnapshot(const volScalarField& field) const;
    void putBackOldTimeSnapshot(
        volScalarField& field,
        const oldTimeSnap& snap) const;

    // Layer-1 helpers (only used when momentSourceActive_): recompute the
    // vapor mole fraction from the current species states, then run the
    // R2 fixed point that fills the Ystar reconstruction fields.
    void computeXvField();
    void updateLayer1Sources();

public:
    TypeName("DAContrailFoam");

    // Constructors
    
    //- Construct from components
    DAResidualContrailFoam(
        const word modelType,
        const fvMesh& mesh,
        const DAOption& daOption,
        const DAModel& daModel,
        const DAIndex& daIndex);

    //- Destructor
    virtual ~DAResidualContrailFoam()
    {
    }

    // Members

    /// clear the members
    virtual void clear();

    /// compute residual
    virtual void calcResiduals(const dictionary& options);

    /// update any intermediate variables that are dependent on state variables and are used in calcResiduals
    virtual void updateIntermediateVariables();

    /// update the boundary condition for all the states in the selected solver
    virtual void correctBoundaryConditions();

    virtual void calcPCMatWithFvMatrix(Mat PCMat);

    virtual void reconstructDerivedOldTimeFields(const label oldTimeLevel);

    virtual void restoreDerivedOldTimeFields();
};

} // End namespace Foam

#endif

// ************************************************************************* //


