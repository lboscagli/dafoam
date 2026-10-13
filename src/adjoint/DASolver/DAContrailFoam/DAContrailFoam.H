/*---------------------------------------------------------------------------*\
    DAFoam  : Discrete Adjoint with OpenFOAM
    Version : v5

    Description:
        Skeleton implementation of DAContrailFoam
\*---------------------------------------------------------------------------*/

#ifndef DAContrailFoam_H
#define DAContrailFoam_H

#include "DASolver.H"
#include "addToRunTimeSelectionTable.H"
#include "psiReactionThermo.H"
#include "pimpleControlDF.H"
#include "pressureControl.H"

#if !defined(CODI_ADF) && !defined(CODI_ADR)
#include "aerosolMicrophysics.H"
#endif

namespace Foam
{

class DAContrailFoam
    : public DASolver
{
protected:
    /// simple pointer
    autoPtr<pimpleControlDF> pimplePtr_;

    /// thermal model (owns the registered p and T fields)
    autoPtr<psiReactionThermo> pThermoPtr_;

    /// density field pointer
    autoPtr<volScalarField> rhoPtr_;

    /// velocity field pointer
    autoPtr<volVectorField> UPtr_;

    /// surface flux field pointer
    autoPtr<surfaceScalarField> phiPtr_;

    /// pressure time deriv pointer
    autoPtr<volScalarField> dpdtPtr_;

    /// kinetic energy pointer
    autoPtr<volScalarField> KPtr_;

    /// turbulence pointer
    autoPtr<compressible::turbulenceModel> turbulencePtr_;

    /// DATurbulenceModel pointer
    autoPtr<DATurbulenceModel> daTurbulenceModelPtr_;

    /// pressure control pointer
    autoPtr<pressureControl> pressureControlPtr_;

    /// MRF zone list pointer
    autoPtr<IOMRFZoneListDF> MRFPtr_;

    /// aerosol moment fields (6 per mode, owning per-phase lists)
    autoPtr<PtrList<volScalarField>> Y_M0_aPtr_;
    autoPtr<PtrList<volScalarField>> Y_M1_aPtr_;
    autoPtr<PtrList<volScalarField>> Y_M0_lPtr_;
    autoPtr<PtrList<volScalarField>> Y_M1_lPtr_;
    autoPtr<PtrList<volScalarField>> Y_M0_iPtr_;
    autoPtr<PtrList<volScalarField>> Y_M1_iPtr_;
    label nMomentModes_ = 0;

    /// aerosol/PBE control switches (controlDict; default off so existing
    /// cases keep bitwise P16 behaviour)
    Switch aerosolActive_;
    Switch massCouplingActive_;
    Switch heatCouplingActive_;

    /// time-lagged PBE gas coupling fields (NO_READ: reset on restart)
    autoPtr<volScalarField> vaporSinkPtr_;
    autoPtr<volScalarField> latentSourcePtr_;

    /// saturation/diagnostic fields for the PBE step
    autoPtr<volScalarField> Xv_localPtr_;
    autoPtr<volScalarField> pv_localPtr_;
    autoPtr<volScalarField> Sw_localPtr_;
    autoPtr<volScalarField> Si_localPtr_;

#if !defined(CODI_ADF) && !defined(CODI_ADR)
    /// CASSANDRA aerosol microphysics (PBE) library model; double-only
    autoPtr<aerosolMicrophysics> aerosolMicrophysicsPtr_;
#endif

    /// write the mesh together with the reduceIO adjoint states
    label reduceIOWriteMesh_ = 0;

public:
    TypeName("DAContrailFoam");


    // Constructors
    DAContrailFoam(char* argsAll, PyObject* pyOptions);
    virtual ~DAContrailFoam() {}

    virtual void initSolver();
    virtual label solvePrimal();
};

} // End namespace Foam

#endif
