/*---------------------------------------------------------------------------*\

    DAFoam  : Discrete Adjoint with OpenFOAM
    Version : v5

    Description:
        Wall-temperature profile misfit against the Fagan observations
        (N2.0 addendum sections 1, 2 and 2.1).

        The class loads a *numeric* observation table from its function
        options (radial edges, z-slab edges, T_exp, reference radii,
        station heights, r-cut, optional weights/coeffs) and evaluates
        one of three scalars from the cell-volume-weighted means of a
        radial bin x z-slab:

          mean     - a single observation mean (obsIndex); with
                     timeOp "average" over the statistics window it
                     reports T_bar_i, from which the driver assembles J
          misfit   - the per-step squared misfit J_k (diagnostic; its
                     window average is NOT the addendum J)
          gradForm - the frozen-coefficient linear form sum_i c_i mean_i;
                     with timeOp "average" its gradient is exactly dJ

        Options never carry file paths: DAFoam stores Python strings as
        Foam::word, which cannot round-trip a "/" (see profile_misfit.py).

\*---------------------------------------------------------------------------*/

#ifndef DAFunctionProfileMisfit_H
#define DAFunctionProfileMisfit_H

#include "DAFunction.H"
#include "wordList.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

class DAFunctionProfileMisfit
    : public DAFunction
{

protected:
    /// field name (T)
    word varName_;

    /// mean | misfit | gradForm
    word mode_;

    /// observation index for mode "mean" (0 .. nObs_-1)
    label obsIndex_;

    /// r-cut used to build the point set (addendum section 1)
    scalar rCut_;

    /// mesh outer square half-width, e_9 (addendum section 2.1)
    scalar rOuter_;

    /// mesh bounding box z range for the slab intersection
    scalar zLo_;
    scalar zHi_;

    /// radial edges, nBins_ + 1 entries (addendum section 2.1)
    scalarList rEdges_;

    /// z-slab edges, nSlabs_ + 1 entries (addendum section 2.1)
    scalarList zEdges_;

    /// observation temperatures [K], nObs_ entries, index j * nBins_ + k
    scalarList tExp_;

    /// kept radii of the reference station, nBins_ entries
    scalarList rRef_;

    /// station heights [m], nSlabs_ entries
    scalarList stationZ_;

    /// weights, nObs_ entries (default all 1)
    scalarList weights_;

    /// frozen coefficients for mode "gradForm", nObs_ entries
    scalarList coeffs_;

    /// observation file basenames (provenance only, no path separator)
    wordList csvNames_;

    label nBins_;
    label nSlabs_;
    label nObs_;

    /// read and validate the observation table from functionDict_
    void loadObservations();

    /// radial bin index for a radius, -1 outside [e_0, e_nBins)
    label binIndex(const scalar radius) const;

    /// z-slab index for a height, -1 outside the slab range
    label slabIndex(const scalar z) const;

public:
    TypeName("profileMisfit");

    DAFunctionProfileMisfit(
        const fvMesh& mesh,
        const DAOption& daOption,
        const DAModel& daModel,
        const DAIndex& daIndex,
        const word functionName);

    virtual ~DAFunctionProfileMisfit()
    {
    }

    virtual scalar calcFunction();
};

} // End namespace Foam

#endif
