/*---------------------------------------------------------------------------*\

    DAFoam  : Discrete Adjoint with OpenFOAM
    Version : v5

\*---------------------------------------------------------------------------*/

#include "DAFunctionRadialSlabMean.H"

namespace Foam
{

defineTypeNameAndDebug(DAFunctionRadialSlabMean, 0);
addToRunTimeSelectionTable(DAFunction, DAFunctionRadialSlabMean, dictionary);

DAFunctionRadialSlabMean::DAFunctionRadialSlabMean(
    const fvMesh& mesh,
    const DAOption& daOption,
    const DAModel& daModel,
    const DAIndex& daIndex,
    const word functionName)
    : DAFunction(mesh, daOption, daModel, daIndex, functionName),
      zMin_(0.0),
      zMax_(0.0),
      rMin_(0.0),
      rMax_(0.0)
{
    functionDict_.readEntry<word>("varName", varName_);
    functionDict_.readEntry<scalar>("zMin", zMin_);
    functionDict_.readEntry<scalar>("zMax", zMax_);
    functionDict_.readEntry<scalar>("rMin", rMin_);
    functionDict_.readEntry<scalar>("rMax", rMax_);

    if (zMin_ >= zMax_ || rMin_ < 0.0 || rMin_ >= rMax_)
    {
        FatalErrorIn("DAFunctionRadialSlabMean")
            << "Invalid objective bounds for \"" << functionName_ << "\": "
            << "zMin=" << zMin_ << ", zMax=" << zMax_
            << ", rMin=" << rMin_ << ", rMax=" << rMax_
            << abort(FatalError);
    }
}

scalar DAFunctionRadialSlabMean::calcFunction()
{
    const objectRegistry& db = mesh_.thisDb();
    const volScalarField& var = db.lookupObject<volScalarField>(varName_);
    const scalarField& cellVolumes = mesh_.V();

    scalar weightedSum = 0.0;
    scalar selectedVolume = 0.0;

    forAll(cellSources_, sourceI)
    {
        const label cellI = cellSources_[sourceI];
        const vector& centre = mesh_.C()[cellI];
        const scalar radius = Foam::sqrt(sqr(centre.x()) + sqr(centre.y()));

        if (centre.z() >= zMin_ && centre.z() < zMax_
            && radius >= rMin_ && radius < rMax_)
        {
            const scalar volume = cellVolumes[cellI];
            weightedSum += volume * var[cellI];
            selectedVolume += volume;
        }
    }

    reduce(weightedSum, sumOp<scalar>());
    reduce(selectedVolume, sumOp<scalar>());

    if (selectedVolume <= VSMALL)
    {
        FatalErrorIn("DAFunctionRadialSlabMean::calcFunction")
            << "Objective \"" << functionName_
            << "\" selected no cell volume. Check the mesh and radial/slab "
            << "bounds."
            << abort(FatalError);
    }

    scalar functionValue = scale_ * weightedSum / selectedVolume;
    this->calcRefVar(functionValue);
    return functionValue;
}

} // End namespace Foam
