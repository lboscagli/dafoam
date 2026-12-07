/*---------------------------------------------------------------------------*\

    DAFoam  : Discrete Adjoint with OpenFOAM
    Version : v5

\*---------------------------------------------------------------------------*/

#include "DAStateInfoContrailFoam.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

defineTypeNameAndDebug(DAStateInfoContrailFoam, 0);
addToRunTimeSelectionTable(DAStateInfo, DAStateInfoContrailFoam, dictionary);
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

DAStateInfoContrailFoam::DAStateInfoContrailFoam(
    const word modelType,
    const fvMesh& mesh,
    const DAOption& daOption,
    const DAModel& daModel)
    : DAStateInfo(modelType, mesh, daOption, daModel)
{
    /*
    Description:
        Register the names of state variables.
        N2 is reconstructed as the inert species, so it is not included in the
        active gas-phase states.
    */

    stateInfo_["volScalarStates"].append("p");
    stateInfo_["volScalarStates"].append("T");
    stateInfo_["volScalarStates"].append("O2");
    stateInfo_["volScalarStates"].append("CO2");
    stateInfo_["volScalarStates"].append("H2O");
    stateInfo_["volVectorStates"].append("U");
    stateInfo_["surfaceScalarStates"].append("phi");
    stateInfo_["modelStates"].append("nut");

    daModel.correctModelStates(stateInfo_["modelStates"]);

    const label nMomentModes =
        mesh.time().controlDict().getOrDefault<label>("nAerosolModes", 0);
    const word momentPhase[3] = {"a", "l", "i"};
    for (label j = 0; j < nMomentModes; ++j)
    {
        // G-N1f: the N1.2 Layer-1 growth sources couple moment residuals
        // cross-moment within a mode (the deactivation branches write
        // S_M0a/S_M1a from M0l and M0i transfers), so each moment residual
        // must declare all six moment states of its mode, not only itself.
        // With the self-only declaration, validateColoring accepts a
        // coloring in which cross-coupled columns share a color, and the
        // calcdRdWT extraction then mixes their rows (G-N1f: M0a rows
        // 735x off vs directional FD, M1a rows exact).
        wordList modeMoments;
        for (label ph = 0; ph < 3; ++ph)
        {
            for (label q = 0; q < 2; ++q)
            {
                modeMoments.append(
                    "Y_M" + Foam::name(q) + "_" + momentPhase[ph]
                  + "_mode" + Foam::name(j));
            }
        }

        wordList lv0{"U", "p", "T", "O2", "CO2", "H2O", "nut", "phi"};
        forAll(modeMoments, mj)
        {
            lv0.append(modeMoments[mj]);
        }

        forAll(modeMoments, mi)
        {
            const word& mState = modeMoments[mi];
            stateInfo_["volScalarStates"].append(mState);

            const word mRes = mState + "Res";
            stateResConInfo_.set(
                mRes,
                {
                    lv0,
                    {"U", "p", "T", "O2", "CO2", "H2O", "nut", mState},
                    {"U", "p", "T", "O2", "CO2", "H2O", mState}
                });
            daModel.correctStateResidualModelCon(stateResConInfo_[mRes]);
        }
    }

    /*
    Description:
        Conservative connectivity for the reduced gas-phase-only contrailFoam model.
        We initialize all gas-phase residuals at level zero against the full set of
        active gas-phase state variables, the turbulence viscosity, and the flux.

        D4 P3: the dynamicKEqn turbulence model recomputes nut = Ck(U,k)*sqrt(k)*delta
        inside every residual evaluation (DAResidual::masterFunction ->
        daModel.updateIntermediateVariables -> correctNut). The Ck/Ce filter chains
        (filter_ + simpleFilter_) give nut a 4-hop U stencil, and residuals that use
        nuEff/alphat (URes via nuEff, TRes via alphat, kRes via G/Ce/laplacian) carry
        smooth U derivatives out to 5 hops. Single-state FD sweeps confirmed smooth
        missing edges at hops 3-5 with magnitudes up to O(100); levels 3-5 with {"U"}
        restore them. pRes/phiRes/species rows showed no missing smooth edges.
    */

    stateResConInfo_.set(
        "URes",
        {
            {"U", "p", "T", "O2", "CO2", "H2O", "nut", "phi"}, // lv0
            {"U", "p", "T", "O2", "CO2", "H2O", "nut"}, // lv1
            {"U", "p", "T", "O2", "CO2", "H2O"}, // lv2
            {"U"}, // lv3: nut(U) chain
            {"U"}, // lv4: nut(U) chain
            {"U"} // lv5: nuEff-at-faces nut(U) chain
        });

    stateResConInfo_.set(
        "TRes",
        {
            {"U", "p", "T", "O2", "CO2", "H2O", "nut", "phi"}, // lv0
            {"U", "p", "T", "O2", "CO2", "H2O", "nut"}, // lv1
            {"U", "p", "T", "O2", "CO2", "H2O"}, // lv2
            {"U"}, // lv3: alphat(U) chain
            {"U"}, // lv4: alphat(U) chain
            {"U"} // lv5: alphat(U) chain
        });

    stateResConInfo_.set(
        "pRes",
        {
            {"U", "p", "T", "O2", "CO2", "H2O", "nut", "phi"}, // lv0
            {"U", "p", "T", "O2", "CO2", "H2O", "nut", "phi"}, // lv1
            {"U", "p", "T", "O2", "CO2", "H2O", "nut"}, // lv2
            {"U"} // lv3
        });

    stateResConInfo_.set(
        "phiRes",
        {
            {"U", "p", "T", "O2", "CO2", "H2O", "nut", "phi"}, // lv0
            {"U", "p", "T", "O2", "CO2", "H2O", "nut"}, // lv1
            {"U", "p", "T", "O2", "CO2", "H2O"} // lv2
        });

    stateResConInfo_.set(
        "O2Res",
        {
            {"U", "p", "T", "O2", "CO2", "H2O", "nut", "phi"}, // lv0
            {"U", "p", "T", "O2", "CO2", "H2O", "nut"}, // lv1
            {"U", "p", "T", "O2", "CO2", "H2O"} // lv2
        });

    stateResConInfo_.set(
        "CO2Res",
        {
            {"U", "p", "T", "O2", "CO2", "H2O", "nut", "phi"}, // lv0
            {"U", "p", "T", "O2", "CO2", "H2O", "nut"}, // lv1
            {"U", "p", "T", "O2", "CO2", "H2O"} // lv2
        });

    stateResConInfo_.set(
        "H2ORes",
        {
            {"U", "p", "T", "O2", "CO2", "H2O", "nut", "phi"}, // lv0
            {"U", "p", "T", "O2", "CO2", "H2O", "nut"}, // lv1
            {"U", "p", "T", "O2", "CO2", "H2O"} // lv2
        });

    daModel.correctStateResidualModelCon(stateResConInfo_["URes"]);
    daModel.correctStateResidualModelCon(stateResConInfo_["TRes"]);
    daModel.correctStateResidualModelCon(stateResConInfo_["pRes"]);
    daModel.correctStateResidualModelCon(stateResConInfo_["phiRes"]);
    daModel.correctStateResidualModelCon(stateResConInfo_["O2Res"]);
    daModel.correctStateResidualModelCon(stateResConInfo_["CO2Res"]);
    daModel.correctStateResidualModelCon(stateResConInfo_["H2ORes"]);

    daModel.addModelResidualCon(stateResConInfo_);

    // G-N1f: DADynamicKEqn::addModelResidualCon declares kRes against
    // {U, T, p, k, phi} only, but the k equation reads nuEff/rho through
    // the species-dependent mixture density rho = rho(p, T, Y), so kRes
    // couples to the species fields. FD ground truth on the G-N1f probe
    // case: J[kRes, {O2,CO2,H2O}] ~ 1.3e4 / 3.9e4 / 5.9e4 while the
    // assembled dRdWT had exact zeros there (the coloring mixed the
    // species columns into k-residual rows). Append the species at levels
    // 0-2 (cell-local and face-flux density couplings), mirroring the
    // gas-phase residual declarations above.
    if (stateResConInfo_.found("kRes"))
    {
        const wordList kSpecies{"O2", "CO2", "H2O"};
        for (label lv = 0; lv < 3 && lv < stateResConInfo_["kRes"].size(); lv++)
        {
            forAll(kSpecies, si)
            {
                stateResConInfo_["kRes"][lv].append(kSpecies[si]);
            }
        }
    }
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
