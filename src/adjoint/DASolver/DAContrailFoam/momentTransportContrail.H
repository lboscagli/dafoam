// Volume-specific transport of the aerosol moment fields, ported from
// CASSANDRA contrailFoam/solveTransportStep.H (commit 7fe4752), nonInertial
// branch only (lowStokes is rejected up front in createFieldsContrail.H):
//   ddt(Y) + div(phiGasVol, Y) - laplacian(Dmoment, Y) == fvOptions(Y)
// with phiGasVol = phi/interpolate(rhoSafe) [m3/s] the volumetric carrier
// flux and Dmoment = muEff/(rhoSafe*Sc) [m2/s].
// The moment residual block of DAResidualContrailFoam.C must stay the exact
// mirror of this equation.

if (nMomentModes_ > 0)
{
    const dimensionedScalar rhoFloor
    (
        "rhoFloor",
        rho.dimensions(),
        1.0e-12
    );

    const volScalarField rhoSafe
    (
        IOobject(
            "rhoSafeTransport",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        max(rho, rhoFloor)
    );

    const surfaceScalarField phiGasVol
    (
        IOobject(
            "phiGasVolTransport",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        phi/fvc::interpolate(rhoSafe)
    );

    const volScalarField Dmoment
    (
        IOobject(
            "DmomentTransport",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        turbulence.muEff()/(rhoSafe*Sc)
    );

    const word momentPhase[3] = {"a", "l", "i"};
    PtrList<volScalarField>* phaseLists[6] = {
        &Y_M0_a, &Y_M1_a, &Y_M0_l, &Y_M1_l, &Y_M0_i, &Y_M1_i
    };

    for (label j = 0; j < nMomentModes_; ++j)
    {
        for (label momentIdx = 0; momentIdx < 6; ++momentIdx)
        {
            const label q = momentIdx % 2;
            const label ph = (momentIdx / 2) % 3;
            const word solverName = "M" + Foam::name(q) + "_" + momentPhase[ph];

            volScalarField& moment = (*phaseLists[momentIdx])[j];

            fvScalarMatrix momentEqn
            (
                fvm::ddt(moment)
              + fvm::div(phiGasVol, moment, "div(phi,Y)")
              - fvm::laplacian(Dmoment, moment)
             ==
                fvOptions(moment)
            );

            momentEqn.relax();

            fvOptions.constrain(momentEqn);

            SolverPerformance<scalar> solverMoment =
                momentEqn.solve(mesh.solver(solverName));
            DAUtility::primalResidualControl(
                solverMoment, pimplePrintToScreen, moment.name(),
                daGlobalVarPtr_->primalMaxRes
            );

            fvOptions.correct(moment);

            moment.max(dimensionedScalar("zero", moment.dimensions(), 0.0));
            moment.correctBoundaryConditions();
        }
    }
}
