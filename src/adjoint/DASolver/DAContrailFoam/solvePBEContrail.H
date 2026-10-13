// Prompt 17: local PBE step for DAContrailFoam
// Ported verbatim from CASSANDRA contrailFoam/solvePBEStep.H semantics:
// moments are updated here; the vapour/latent gas coupling is applied in the
// NEXT step via rhoEqnContrail.H/YEqnContrail.H/hEqnContrail.H. No PBE
// adjoint exists: residual/adjoint scope remains PBE-off only.

Info<< "### ENTER solvePBEContrail t=" << runTime.value() << nl;

// Thermodynamic state (references, not copies)
const volScalarField& T_local = thermo.T();
const volScalarField& p_local = thermo.p();

// updates persistent Xv_local, pv_local, Sw_local, Si_local
#include "computeSaturationRatios.H"

// reset all process sources
aerosolMicrophysicsPtr_().resetSources();

// optional separate activation transfer routine
aerosolMicrophysicsPtr_().computeActivation(
    T_local, p_local, Sw_local, runTime.deltaTValue());

// unified growth routine (activation-gated + freezing split + coupling sources)
aerosolMicrophysicsPtr_().computeGrowth(
    T_local, p_local, Xv_local, runTime.deltaTValue());

// update moments
for (label j = 0; j < aerosolMicrophysicsPtr_().nModes(); ++j)
{
    Y_M0_a[j] += runTime.deltaT()*aerosolMicrophysicsPtr_().S_M0_a()[j];
    Y_M1_a[j] += runTime.deltaT()*aerosolMicrophysicsPtr_().S_M1_a()[j];

    Y_M0_l[j] += runTime.deltaT()*aerosolMicrophysicsPtr_().S_M0_l()[j];
    Y_M1_l[j] += runTime.deltaT()*aerosolMicrophysicsPtr_().S_M1_l()[j];

    Y_M0_i[j] += runTime.deltaT()*aerosolMicrophysicsPtr_().S_M0_i()[j];
    Y_M1_i[j] += runTime.deltaT()*aerosolMicrophysicsPtr_().S_M1_i()[j];

    Y_M0_a[j].max(dimensionedScalar("zero", Y_M0_a[j].dimensions(), 0.0));
    Y_M1_a[j].max(dimensionedScalar("zero", Y_M1_a[j].dimensions(), 0.0));
    Y_M0_l[j].max(dimensionedScalar("zero", Y_M0_l[j].dimensions(), 0.0));
    Y_M1_l[j].max(dimensionedScalar("zero", Y_M1_l[j].dimensions(), 0.0));
    Y_M0_i[j].max(dimensionedScalar("zero", Y_M0_i[j].dimensions(), 0.0));
    Y_M1_i[j].max(dimensionedScalar("zero", Y_M1_i[j].dimensions(), 0.0));
}

// do NOT directly modify Y/h here (applied in YEqnContrail.H/hEqnContrail.H)
