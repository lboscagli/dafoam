{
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
                fvm::ddt(rho, moment)
              + fvm::div(phi, moment)
              - fvm::laplacian(turbulence.muEff()/Sc, moment)
             ==
                fvOptions(rho, moment)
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
        }
    }
}
