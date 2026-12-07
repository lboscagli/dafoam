/*---------------------------------------------------------------------------*\

    DAFoam  : Discrete Adjoint with OpenFOAM
    Version : v5

    Description:
        Volume-weighted scalar mean over a radial annular axial slab

\*---------------------------------------------------------------------------*/

#ifndef DAFunctionRadialSlabMean_H
#define DAFunctionRadialSlabMean_H

#include "DAFunction.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

class DAFunctionRadialSlabMean
    : public DAFunction
{

protected:
    word varName_;
    scalar zMin_;
    scalar zMax_;
    scalar rMin_;
    scalar rMax_;

public:
    TypeName("radialSlabMean");

    DAFunctionRadialSlabMean(
        const fvMesh& mesh,
        const DAOption& daOption,
        const DAModel& daModel,
        const DAIndex& daIndex,
        const word functionName);

    virtual ~DAFunctionRadialSlabMean()
    {
    }

    virtual scalar calcFunction();
};

} // End namespace Foam

#endif
