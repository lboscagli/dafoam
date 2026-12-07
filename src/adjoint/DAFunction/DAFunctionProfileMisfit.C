/*---------------------------------------------------------------------------*\

    DAFoam  : Discrete Adjoint with OpenFOAM
    Version : v5

\*---------------------------------------------------------------------------*/

#include "DAFunctionProfileMisfit.H"

namespace Foam
{

defineTypeNameAndDebug(DAFunctionProfileMisfit, 0);
addToRunTimeSelectionTable(DAFunction, DAFunctionProfileMisfit, dictionary);

DAFunctionProfileMisfit::DAFunctionProfileMisfit(
    const fvMesh& mesh,
    const DAOption& daOption,
    const DAModel& daModel,
    const DAIndex& daIndex,
    const word functionName)
    : DAFunction(mesh, daOption, daModel, daIndex, functionName),
      varName_("T"),
      mode_("mean"),
      obsIndex_(-1),
      rCut_(0.0),
      rOuter_(0.0),
      zLo_(0.0),
      zHi_(0.0),
      nBins_(0),
      nSlabs_(0),
      nObs_(0)
{
    functionDict_.readEntry<word>("varName", varName_);
    functionDict_.readEntry<word>("mode", mode_);
    functionDict_.readEntry<scalar>("rCut", rCut_);
    functionDict_.readEntry<scalar>("rOuter", rOuter_);
    functionDict_.readEntry<scalar>("zLo", zLo_);
    functionDict_.readEntry<scalar>("zHi", zHi_);
    functionDict_.readEntry<scalarList>("rEdges", rEdges_);
    functionDict_.readEntry<scalarList>("zEdges", zEdges_);
    functionDict_.readEntry<scalarList>("tExp", tExp_);
    functionDict_.readEntry<scalarList>("rRef", rRef_);
    functionDict_.readEntry<scalarList>("stationZ", stationZ_);
    obsIndex_ = functionDict_.lookupOrDefault<label>("obsIndex", -1);

    // provenance only: the five CSV basenames (no path separator, so the
    // word round-trip in DAUtility::pyDict2OFDict is lossless)
    if (functionDict_.found("csvNames"))
    {
        functionDict_.readEntry<wordList>("csvNames", csvNames_);
    }

    nBins_ = label(rEdges_.size()) - 1;
    nSlabs_ = label(zEdges_.size()) - 1;
    if (nBins_ < 1 || nSlabs_ < 1)
    {
        FatalErrorIn("DAFunctionProfileMisfit")
            << "rEdges/zEdges of objective \"" << functionName_
            << "\" must hold at least two edges each, got "
            << rEdges_.size() << " and " << zEdges_.size()
            << abort(FatalError);
    }
    nObs_ = nBins_ * nSlabs_;

    if (functionDict_.found("weights"))
    {
        functionDict_.readEntry<scalarList>("weights", weights_);
    }
    else
    {
        weights_.setSize(nObs_, scalar(1.0));
    }
    if (functionDict_.found("coeffs"))
    {
        functionDict_.readEntry<scalarList>("coeffs", coeffs_);
    }

    this->loadObservations();
}

void DAFunctionProfileMisfit::loadObservations()
{
    if (tExp_.size() != nObs_)
    {
        FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
            << "tExp of objective \"" << functionName_ << "\" has "
            << tExp_.size() << " entries, expected nObs = nBins * nSlabs = "
            << nObs_ << abort(FatalError);
    }
    if (rRef_.size() != nBins_)
    {
        FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
            << "rRef of objective \"" << functionName_ << "\" has "
            << rRef_.size() << " entries, expected " << nBins_
            << abort(FatalError);
    }
    if (stationZ_.size() != nSlabs_)
    {
        FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
            << "stationZ of objective \"" << functionName_ << "\" has "
            << stationZ_.size() << " entries, expected " << nSlabs_
            << abort(FatalError);
    }
    if (weights_.size() != nObs_)
    {
        FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
            << "weights of objective \"" << functionName_ << "\" has "
            << weights_.size() << " entries, expected " << nObs_
            << abort(FatalError);
    }

    // edges: strictly increasing, e_0 = 0, e_nBins = rOuter (addendum 2.1)
    for (label i = 1; i < label(rEdges_.size()); ++i)
    {
        if (!(rEdges_[i] > rEdges_[i - 1]))
        {
            FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
                << "rEdges of objective \"" << functionName_
                << "\" are not strictly increasing at index " << i
                << abort(FatalError);
        }
    }
    for (label i = 1; i < label(zEdges_.size()); ++i)
    {
        if (!(zEdges_[i] > zEdges_[i - 1]))
        {
            FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
                << "zEdges of objective \"" << functionName_
                << "\" are not strictly increasing at index " << i
                << abort(FatalError);
        }
    }
    if (mag(rEdges_[0]) > SMALL)
    {
        FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
            << "e_0 of objective \"" << functionName_ << "\" must be 0, got "
            << rEdges_[0] << abort(FatalError);
    }
    if (mag(rEdges_[nBins_] - rOuter_) > 1.0e-12)
    {
        FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
            << "e_nBins of objective \"" << functionName_ << "\" must equal "
            << "rOuter = " << rOuter_ << ", got " << rEdges_[nBins_]
            << abort(FatalError);
    }
    if (zEdges_[0] < zLo_ - SMALL || zEdges_[nSlabs_] > zHi_ + SMALL)
    {
        FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
            << "zEdges of objective \"" << functionName_
            << "\" must lie inside the mesh box [" << zLo_ << ", " << zHi_
            << "], got [" << zEdges_[0] << ", " << zEdges_[nSlabs_] << "]"
            << abort(FatalError);
    }

    // the r-cut must keep exactly the reference points (addendum section 1)
    if (rCut_ < rRef_[nBins_ - 1] - SMALL || rCut_ > rOuter_ + SMALL)
    {
        FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
            << "rCut = " << rCut_ << " of objective \"" << functionName_
            << "\" must lie in [" << rRef_[nBins_ - 1] << ", " << rOuter_
            << "]" << abort(FatalError);
    }

    // alignment rule (addendum section 2.1): reference point k sits in
    // bin k and station j sits in slab j
    for (label k = 0; k < nBins_; ++k)
    {
        if (this->binIndex(rRef_[k]) != k)
        {
            FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
                << "alignment violation in objective \"" << functionName_
                << "\": reference point " << k << " at r = " << rRef_[k]
                << " does not fall in bin " << k << abort(FatalError);
        }
    }
    for (label j = 0; j < nSlabs_; ++j)
    {
        if (this->slabIndex(stationZ_[j]) != j)
        {
            FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
                << "alignment violation in objective \"" << functionName_
                << "\": station " << j << " at z = " << stationZ_[j]
                << " does not fall in slab " << j << abort(FatalError);
        }
    }

    if (mode_ == "mean")
    {
        if (obsIndex_ < 0 || obsIndex_ >= nObs_)
        {
            FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
                << "mode \"mean\" of objective \"" << functionName_
                << "\" needs obsIndex in [0, " << nObs_ - 1 << "], got "
                << obsIndex_ << abort(FatalError);
        }
    }
    else if (mode_ == "misfit")
    {
        // weights already validated above
    }
    else if (mode_ == "gradForm")
    {
        if (coeffs_.size() != nObs_)
        {
            FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
                << "mode \"gradForm\" of objective \"" << functionName_
                << "\" needs " << nObs_ << " coeffs, got " << coeffs_.size()
                << abort(FatalError);
        }
    }
    else
    {
        FatalErrorIn("DAFunctionProfileMisfit::loadObservations")
            << "unknown mode \"" << mode_ << "\" of objective \""
            << functionName_ << "\". Options are: mean, misfit, gradForm"
            << abort(FatalError);
    }
}

label DAFunctionProfileMisfit::binIndex(const scalar radius) const
{
    for (label k = 0; k < nBins_; ++k)
    {
        if (radius >= rEdges_[k] && radius < rEdges_[k + 1])
        {
            return k;
        }
    }
    return -1;
}

label DAFunctionProfileMisfit::slabIndex(const scalar z) const
{
    for (label j = 0; j < nSlabs_; ++j)
    {
        if (z >= zEdges_[j] && z < zEdges_[j + 1])
        {
            return j;
        }
    }
    return -1;
}

scalar DAFunctionProfileMisfit::calcFunction()
{
    const objectRegistry& db = mesh_.thisDb();
    const volScalarField& var = db.lookupObject<volScalarField>(varName_);
    const scalarField& cellVolumes = mesh_.V();

    scalarList sumV(nObs_, scalar(0.0));
    scalarList sumVT(nObs_, scalar(0.0));

    forAll(cellSources_, sourceI)
    {
        const label cellI = cellSources_[sourceI];
        const vector& centre = mesh_.C()[cellI];
        const scalar radius = Foam::sqrt(sqr(centre.x()) + sqr(centre.y()));

        // cell rule (addendum section 2.1): centroid in bin k AND slab j
        const label k = this->binIndex(radius);
        if (k < 0)
        {
            continue;
        }
        const label j = this->slabIndex(centre.z());
        if (j < 0)
        {
            continue;
        }

        const label idx = j * nBins_ + k;
        const scalar volume = cellVolumes[cellI];
        sumV[idx] += volume;
        sumVT[idx] += volume * var[cellI];
    }

    forAll(sumV, idx)
    {
        reduce(sumV[idx], sumOp<scalar>());
        reduce(sumVT[idx], sumOp<scalar>());
    }

    scalarList means(nObs_, scalar(0.0));
    label nEmpty = 0;
    forAll(means, idx)
    {
        if (sumV[idx] <= VSMALL)
        {
            nEmpty++;
        }
        else
        {
            means[idx] = sumVT[idx] / sumV[idx];
        }
    }
    if (nEmpty > 0)
    {
        FatalErrorIn("DAFunctionProfileMisfit::calcFunction")
            << "EMPTY_BIN: " << nEmpty << " of " << nObs_
            << " bin x slab slots of objective \"" << functionName_
            << "\" contain no cell volume. The addendum N2.0 results are "
            << "void and the staging must be re-checked."
            << abort(FatalError);
    }

    scalar functionValue = 0.0;
    if (mode_ == "mean")
    {
        functionValue = scale_ * means[obsIndex_];
        this->calcRefVar(functionValue);
    }
    else if (mode_ == "misfit")
    {
        forAll(means, idx)
        {
            const scalar d = means[idx] - tExp_[idx];
            functionValue += weights_[idx] * d * d;
        }
        functionValue *= scale_;
    }
    else // gradForm: sum_i c_i * mean_i, frozen coefficients
    {
        forAll(means, idx)
        {
            functionValue += coeffs_[idx] * means[idx];
        }
        functionValue *= scale_;
    }
    return functionValue;
}

} // End namespace Foam

// ************************************************************************* //
