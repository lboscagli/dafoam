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
        for (label ph = 0; ph < 3; ++ph)
        {
            for (label q = 0; q < 2; ++q)
            {
                const word mState =
                    "Y_M" + Foam::name(q) + "_" + momentPhase[ph]
                  + "_mode" + Foam::name(j);
                stateInfo_["volScalarStates"].append(mState);

                const word mRes = mState + "Res";
                stateResConInfo_.set(
                    mRes,
                    {
                        {"U", "p", "T", "O2", "CO2", "H2O", "nut", "phi", mState},
                        {"U", "p", "T", "O2", "CO2", "H2O", "nut", mState},
                        {"U", "p", "T", "O2", "CO2", "H2O", mState}
                    });
                daModel.correctStateResidualModelCon(stateResConInfo_[mRes]);
            }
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
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
