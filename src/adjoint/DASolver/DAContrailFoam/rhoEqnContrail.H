// Explicit continuity update for DAContrailFoam
// Ported from CASSANDRA contrailFoam/rhoEqn.H (Prompt 17: time-lagged PBE
// mass-coupling source, flag-gated; off-path identical to the P16 form)

{
    fvScalarMatrix rhoEqn
    (
        fvm::ddt(rho)
      + fvc::div(phi)
     ==
        fvOptions(rho)
    );

    if (massCouplingActive_)
    {
        rhoEqn -= vaporSink;
    }

    rhoEqn.solve();

    fvOptions.correct(rho);
}
