/*---------------------------------------------------------------------------*\

    DAFoam  : Discrete Adjoint with OpenFOAM
    Version : v5

\*---------------------------------------------------------------------------*/

#include "DAPartDeriv.H"
#include <fstream>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

DAPartDeriv::DAPartDeriv(
    const word modelType,
    const fvMesh& mesh,
    const DAOption& daOption,
    const DAModel& daModel,
    const DAIndex& daIndex,
    const DAJacCon& daJacCon,
    const DAResidual& daResidual)
    : modelType_(modelType),
      mesh_(mesh),
      daOption_(daOption),
      daModel_(daModel),
      daIndex_(daIndex),
      daJacCon_(daJacCon),
      daResidual_(daResidual),
      allOptions_(daOption.getAllOptions())
{
    // initialize stateInfo_
    word solverName = daOption.getOption<word>("solverName");
    autoPtr<DAStateInfo> daStateInfo(DAStateInfo::New(solverName, mesh, daOption, daModel));
    stateInfo_ = daStateInfo->getStateInfo();
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void DAPartDeriv::perturbStates(
    const Vec jacConColors,
    const Vec normStatePerturbVec,
    const Vec fdStepScale,
    const label colorI,
    const scalar delta,
    Vec wVec)
{
    /*
    Descripton:
        Perturb state variable vec such that it can be used to compute 
        perturbed residual vector later
    
    Input:
        jacConColors: the coloring vector for this Jacobian, obtained from Foam::DAJacCon
    
        normStatePerturbVec: state normalization vector, 1.0 means no normalization, the 
        actually perturbation added on the wVec is normStatePerturbVec * fdStepScale * delta

        fdStepScale: per-state FD step scale, |W| + 1.0. The stock absolute
        step (adjPartDerivFDStep.State) is a no-op for large states (e.g.
        moment fields with max|W| ~ 4.5e12 have ULP ~ 1e-3 > 1e-6) and
        quantizes for W ~ 1e10; the relative scale fixes those while
        recovering the absolute step ~ delta for |W| <= 1 (species, phi,
        tiny moment states). G-N1f root cause.

        colorI: we perturb the rows that associated with the coloring index colorI

        delta: the delta value for perturbation the actually perturbation added on 
        the wVec is normStatePerturbVec * fdStepScale * delta

    Input/Output:
        wVec: the perturbed state variable vector

    Example:
        Assuming we have five element in wVec {0.1, 0.5, 1.0, 1.5, 2.0}
        If jacConColors reads {0, 0, 1, 0, 1},
        normStatePerturbVec reads {1.0, 1.0, 0.5, 1.0, 0.1}
        fdStepScale reads {1.1, 1.5, 2.0, 2.5, 3.0}
        colorI = 1, delta = 0.01

        Then after calling this function wVec reads
        {0.1, 0.5, 1.01, 1.5, 2.003}
    */
    PetscInt Istart, Iend;
    VecGetOwnershipRange(jacConColors, &Istart, &Iend);

    const PetscScalar* colorArray;
    VecGetArrayRead(jacConColors, &colorArray);

    const PetscScalar* normStateArray;
    VecGetArrayRead(normStatePerturbVec, &normStateArray);

    const PetscScalar* stepScaleArray;
    VecGetArrayRead(fdStepScale, &stepScaleArray);

    PetscScalar* wVecArray;
    VecGetArray(wVec, &wVecArray);

    PetscScalar deltaVal = 0.0;
    assignValueCheckAD(deltaVal, delta);

    for (label i = Istart; i < Iend; i++)
    {
        label relIdx = i - Istart;
        label colorJ = colorArray[relIdx];
        if (colorI == colorJ)
        {
            wVecArray[relIdx] +=
                deltaVal * normStateArray[relIdx] * stepScaleArray[relIdx];
        }
    }

    VecRestoreArrayRead(jacConColors, &colorArray);
    VecRestoreArray(wVec, &wVecArray);
    VecRestoreArrayRead(normStatePerturbVec, &normStateArray);
    VecRestoreArrayRead(fdStepScale, &stepScaleArray);

    return;
}

void DAPartDeriv::setPartDerivMat(
    const Vec resVec,
    const Vec coloredColumn,
    const label transposed,
    Mat jacMat,
    const scalar jacLowerBound,
    const PetscScalar* fdStepScaleGlobal) const
{
    /*
    Description:
        Set the values from resVec to jacMat
    
    Input:
        resVec: residual vector, obtained after calling the DAResidual::masterFunction

        coloredColumn: a vector to determine the element in resVec is associated with 
        which column in the jacMat. coloredColumn is computed in DAJacCon::calcColoredColumns
        -1 in coloredColumn means don't set values to jacMat for this column

        transposed: whether the jacMat is transposed or not, for dRdWT transpoed = 1, for 
        all the other cases, set it to 0

        jacLowerBound: any |value| that is smaller than lowerBound will be set to zero in PartDerivMat

        fdStepScaleGlobal: replicated per-state FD step scale (|W| + 1.0,
        indexed by global state index). The colored FD measurement stored in
        resVec is J[r,i] * normState_i * fdStepScale_i (see perturbStates);
        dividing by fdStepScale_i recovers the stock J[r,i] * normState_i
        semantics (raw dR/dW when normalizeStates is empty). nullptr skips
        the division (legacy absolute-step behavior).

    Output:
        jacMat: the jacobian matrix to set

    Example:
        Condering a 5 by 5 jacMat with all zeros, and

        resVec
        {
            0.1,
            0.2,
            0.3,
            0.4,
            0.5
        }

        coloredColumn
        {
            -1
            1
            3
            -1
            0
        }

        transposed = 0

        Then, after calling this function, jacMat reads

        0.0  0.0  0.0  0.0  0.0  
        0.0  0.2  0.0  0.0  0.0  
        0.0  0.0  0.0  0.3  0.0  
        0.0  0.0  0.0  0.0  0.0  
        0.5  0.0  0.0  0.0  0.0  
    */

    label rowI, colI;
    PetscScalar val;
    PetscInt Istart, Iend;
    const PetscScalar* resVecArray;
    const PetscScalar* coloredColumnArray;

    VecGetArrayRead(resVec, &resVecArray);
    VecGetArrayRead(coloredColumn, &coloredColumnArray);

    // get the local ownership range
    VecGetOwnershipRange(resVec, &Istart, &Iend);

    // Loop over the owned values of this row and set the corresponding
    // Jacobian entries
    for (PetscInt i = Istart; i < Iend; i++)
    {
        label relIdx = i - Istart;
        colI = coloredColumnArray[relIdx];
        if (colI >= 0)
        {
            rowI = i;
            val = resVecArray[relIdx];
            // remove the per-state FD step scale so the stored entry keeps
            // the stock J * normState semantics (raw J for empty
            // normalizeStates); colI may be off-proc, hence the replicated
            // fdStepScaleGlobal array
            if (fdStepScaleGlobal != nullptr)
            {
                val /= fdStepScaleGlobal[colI];
            }
            // if val < bound, don't set the matrix. The exception is that
            // we always set values for diagonal elements (colI==rowI)
            // Another exception is that jacLowerBound is less than 1e-16
            if (jacLowerBound < 1.0e-16 || fabs(val) > jacLowerBound || colI == rowI)
            {
                if (transposed)
                {
                    MatSetValue(jacMat, colI, rowI, val, INSERT_VALUES);
                }
                else
                {
                    MatSetValue(jacMat, rowI, colI, val, INSERT_VALUES);
                }
            }
        }
    }

    VecRestoreArrayRead(resVec, &resVecArray);
    VecRestoreArrayRead(coloredColumn, &coloredColumnArray);
}

void DAPartDeriv::setNormStatePerturbVec(Vec* normStatePerturbVec)
{
    /*
    Description:
        Set the values for the normStatePerturbVec

    Input/Output:
        normStatePerturbVec: the vector to store the state normalization
        values, this will be used in DAPartDeriv::perturbStates

    The normalization referene values are set in "normalizeStates" in DAOption
    */
    label localSize = daIndex_.nLocalAdjointStates;
    VecCreate(PETSC_COMM_WORLD, normStatePerturbVec);
    VecSetSizes(*normStatePerturbVec, localSize, PETSC_DETERMINE);
    VecSetFromOptions(*normStatePerturbVec);
    VecSet(*normStatePerturbVec, 1.0);

    dictionary normStateDict = allOptions_.subDict("normalizeStates");

    wordList normStateNames = normStateDict.toc();

    forAll(stateInfo_["volVectorStates"], idxI)
    {
        word stateName = stateInfo_["volVectorStates"][idxI];
        if (normStateNames.found(stateName))
        {
            scalar scale = normStateDict.getScalar(stateName);
            PetscScalar scaleValue = 0.0;
            assignValueCheckAD(scaleValue, scale);
            forAll(mesh_.cells(), idxI)
            {
                for (label comp = 0; comp < 3; comp++)
                {
                    label glbIdx = daIndex_.getGlobalAdjointStateIndex(stateName, idxI, comp);
                    VecSetValue(*normStatePerturbVec, glbIdx, scaleValue, INSERT_VALUES);
                }
            }
        }
    }

    forAll(stateInfo_["volScalarStates"], idxI)
    {
        const word stateName = stateInfo_["volScalarStates"][idxI];
        if (normStateNames.found(stateName))
        {
            scalar scale = normStateDict.getScalar(stateName);
            PetscScalar scaleValue = 0.0;
            assignValueCheckAD(scaleValue, scale);
            forAll(mesh_.cells(), idxI)
            {
                label glbIdx = daIndex_.getGlobalAdjointStateIndex(stateName, idxI);
                VecSetValue(*normStatePerturbVec, glbIdx, scaleValue, INSERT_VALUES);
            }
        }
    }

    forAll(stateInfo_["modelStates"], idxI)
    {
        const word stateName = stateInfo_["modelStates"][idxI];
        if (normStateNames.found(stateName))
        {
            scalar scale = normStateDict.getScalar(stateName);
            PetscScalar scaleValue = 0.0;
            assignValueCheckAD(scaleValue, scale);
            forAll(mesh_.cells(), idxI)
            {
                label glbIdx = daIndex_.getGlobalAdjointStateIndex(stateName, idxI);
                VecSetValue(*normStatePerturbVec, glbIdx, scaleValue, INSERT_VALUES);
            }
        }
    }

    forAll(stateInfo_["surfaceScalarStates"], idxI)
    {
        const word stateName = stateInfo_["surfaceScalarStates"][idxI];
        if (normStateNames.found(stateName))
        {
            scalar scale = normStateDict.getScalar(stateName);
            PetscScalar scaleValue = 0.0;

            forAll(mesh_.faces(), faceI)
            {
                if (faceI < daIndex_.nLocalInternalFaces)
                {
                    scale = mesh_.magSf()[faceI];
                    assignValueCheckAD(scaleValue, scale);
                }
                else
                {
                    label relIdx = faceI - daIndex_.nLocalInternalFaces;
                    label patchIdx = daIndex_.bFacePatchI[relIdx];
                    label faceIdx = daIndex_.bFaceFaceI[relIdx];
                    scale = mesh_.magSf().boundaryField()[patchIdx][faceIdx];
                    assignValueCheckAD(scaleValue, scale);
                }

                label glbIdx = daIndex_.getGlobalAdjointStateIndex(stateName, faceI);
                VecSetValue(*normStatePerturbVec, glbIdx, scaleValue, INSERT_VALUES);
            }
        }
    }

    VecAssemblyBegin(*normStatePerturbVec);
    VecAssemblyEnd(*normStatePerturbVec);
}

void DAPartDeriv::initializePartDerivMat(
    const dictionary& options,
    Mat jacMat)
{
    /*
    Description:
        Initialize jacMat
    
    Input:
        options.transposed. Whether to compute the transposed of dRdW
    */

    label transposed = options.getLabel("transposed");

    // now initialize the memory for the jacobian itself
    label localSize = daIndex_.nLocalAdjointStates;

    // create dRdWT
    //MatCreate(PETSC_COMM_WORLD, jacMat);
    MatSetSizes(
        jacMat,
        localSize,
        localSize,
        PETSC_DETERMINE,
        PETSC_DETERMINE);
    MatSetFromOptions(jacMat);
    daJacCon_.preallocatedRdW(jacMat, transposed);
    //MatSetOption(jacMat, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE);
    MatSetUp(jacMat);
    MatZeroEntries(jacMat);
    Info << "Partial derivative matrix created. " << mesh_.time().elapsedCpuTime() << " s" << endl;
}

void DAPartDeriv::calcPartDerivMat(
    const dictionary& options,
    const Vec xvVec,
    const Vec wVec,
    Mat jacMat)
{
    /*
    Description:
        Compute jacMat. We use coloring accelerated finite-difference
    
    Input:

        options.transposed. Whether to compute the transposed of dRdW

        options.isPC: whether to compute the jacMat for preconditioner

        options.lowerBound: any |value| that is smaller than lowerBound will be set to zero in dRdW

        xvVec: the volume mesh coordinate vector

        wVec: the state variable vector
    
    Output:
        jacMat: the partial derivative matrix dRdW to compute
    */

    label transposed = options.getLabel("transposed");

    // initialize coloredColumn vector
    Vec coloredColumn;
    VecDuplicate(wVec, &coloredColumn);
    VecZeroEntries(coloredColumn);

    DAResidual& daResidual = const_cast<DAResidual&>(daResidual_);

    // zero all the matrices
    MatZeroEntries(jacMat);

    Vec wVecNew;
    VecDuplicate(wVec, &wVecNew);
    VecCopy(wVec, wVecNew);

    // initialize residual vectors
    Vec resVecRef, resVec;
    VecDuplicate(wVec, &resVec);
    VecDuplicate(wVec, &resVecRef);
    VecZeroEntries(resVec);
    VecZeroEntries(resVecRef);

    // set up state normalization vector
    Vec normStatePerturbVec;
    this->setNormStatePerturbVec(&normStatePerturbVec);

    // G-N1f: per-state FD step scale |W| + 1.0. The colored forward FD uses
    // perturbation delta * normState * fdStepScale; the stored Jacobian is
    // divided by fdStepScale again (see setPartDerivMat), keeping the stock
    // J * normState entry semantics while making the step relative for large
    // states (fixes the ULP no-op at max|W| ~ 4.5e12 and the 1-ulp
    // quantization at W ~ 1e10) and absolute ~ delta for |W| <= 1.
    Vec fdStepScale;
    VecDuplicate(wVec, &fdStepScale);
    {
        PetscInt IstartS, IendS;
        VecGetOwnershipRange(wVec, &IstartS, &IendS);
        const PetscScalar* wArr;
        VecGetArrayRead(wVec, &wArr);
        PetscScalar* sArr;
        VecGetArray(fdStepScale, &sArr);
        for (PetscInt i = IstartS; i < IendS; i++)
        {
            sArr[i - IstartS] = PetscAbsScalar(wArr[i - IstartS]) + 1.0;
        }
        VecRestoreArrayRead(wVec, &wArr);
        VecRestoreArray(fdStepScale, &sArr);
    }
    // replicated copy so setPartDerivMat can look up the scale of columns
    // that live on another proc (coloredColumn entries are global indices)
    Vec fdStepScaleAll;
    VecScatter fdStepScatter;
    VecScatterCreateToAll(fdStepScale, &fdStepScatter, &fdStepScaleAll);
    VecScatterBegin(
        fdStepScatter, fdStepScale, fdStepScaleAll, INSERT_VALUES,
        SCATTER_FORWARD);
    VecScatterEnd(
        fdStepScatter, fdStepScale, fdStepScaleAll, INSERT_VALUES,
        SCATTER_FORWARD);
    const PetscScalar* fdStepScaleAllArr;
    VecGetArrayRead(fdStepScaleAll, &fdStepScaleAllArr);

    dictionary mOptions;
    mOptions.set("updateState", 1);
    mOptions.set("updateMesh", 0);
    mOptions.set("setResVec", 1);
    mOptions.set("isPC", options.getLabel("isPC"));
    daResidual.masterFunction(mOptions, xvVec, wVec, resVecRef);

    scalar jacLowerBound = options.getScalar("lowerBound");

    scalar delta = daOption_.getSubDictOption<scalar>("adjPartDerivFDStep", "State");
    scalar rDelta = 1.0 / delta;
    PetscScalar rDeltaValue = 0.0;
    assignValueCheckAD(rDeltaValue, rDelta);

    // D4 debug: single-state masterFunction FD probe (serial, probe_stageA)
    if (getenv("D4_DEBUG_SINGLEFD") != nullptr)
    {
        const PetscInt J = 3000; // U@cell1000 comp0
        const PetscInt I = 23372; // TRes@cell1000 row
        Vec wNewD;
        VecDuplicate(wVec, &wNewD);
        VecCopy(wVec, wNewD);
        PetscScalar dlt = 0.0;
        assignValueCheckAD(dlt, delta);
        PetscScalar* warr;
        VecGetArray(wNewD, &warr);
        warr[J] += dlt * (PetscAbsScalar(warr[J]) + 1.0);
        VecRestoreArray(wNewD, &warr);
        Vec resB;
        VecDuplicate(wVec, &resB);
        DAResidual& daResidualMut = const_cast<DAResidual&>(daResidual_);
        daResidualMut.masterFunction(mOptions, xvVec, wNewD, resB);
        PetscScalar vb = 0.0, vr = 0.0;
        VecGetValues(resB, 1, &I, &vb);
        VecGetValues(resVecRef, 1, &I, &vr);
        Info << "D4_DEBUG_SINGLEFD masterFunction single (resB-ref)[23372]/delta = "
             << (vb - vr) / delta << endl;
        VecDestroy(&wNewD);
        VecDestroy(&resB);
    }

    // D4 debug: dump masterFunction baseline/perturbed residual vectors so a
    // python script can diff them value-by-value against DASolver::getResiduals
    // at the identical state (local arrays; serial probe runs only).
    if (getenv("D4_DEBUG_VECTDIFF") != nullptr)
    {
        auto dumpVec = [](const char* path, Vec v)
        {
            const PetscScalar* arr;
            VecGetArrayRead(v, &arr);
            PetscInt n = 0;
            VecGetLocalSize(v, &n);
            std::ofstream f(path, std::ios::binary | std::ios::trunc);
            f.write(reinterpret_cast<const char*>(arr),
                    sizeof(PetscScalar) * label(n));
            f.close();
            VecRestoreArrayRead(v, &arr);
            Info << "D4_DEBUG_VECTDIFF wrote " << path << " n=" << n << endl;
        };
        dumpVec("/tmp/d4_dbg/mf_w.vec", wVec);
        dumpVec("/tmp/d4_dbg/mf_base.vec", resVecRef);

        const PetscInt J = 3000; // U@cell1000 comp0
        Vec wNewD;
        VecDuplicate(wVec, &wNewD);
        VecCopy(wVec, wNewD);
        PetscScalar dlt = 0.0;
        assignValueCheckAD(dlt, delta);
        PetscScalar* warr;
        VecGetArray(wNewD, &warr);
        warr[J] += dlt * (PetscAbsScalar(warr[J]) + 1.0);
        VecRestoreArray(wNewD, &warr);
        Vec resB;
        VecDuplicate(wVec, &resB);
        daResidual.masterFunction(mOptions, xvVec, wNewD, resB);
        dumpVec("/tmp/d4_dbg/mf_pert.vec", resB);
        VecDestroy(&wNewD);
        VecDestroy(&resB);
    }

    label nColors = daJacCon_.getNJacConColors();

    word partDerivName = modelType_;
    if (transposed)
    {
        partDerivName += "T";
    }
    if (options.getLabel("isPC"))
    {
        partDerivName += "PC";
    }

    label printInterval = daOption_.getOption<label>("printInterval");
    for (label color = 0; color < nColors; color++)
    {
        scalar eTime = mesh_.time().elapsedCpuTime();
        // print progress
        if (color % printInterval == 0 or color == nColors - 1)
        {
            Info << partDerivName << ": " << color << " of " << nColors
                 << ", ExecutionTime: " << eTime << " s" << endl;
        }

        // perturb states
        this->perturbStates(
            daJacCon_.getJacConColor(),
            normStatePerturbVec,
            fdStepScale,
            color,
            delta,
            wVecNew);

        // compute residual
        daResidual.masterFunction(mOptions, xvVec, wVecNew, resVec);

        // reset state perburbation
        VecCopy(wVec, wVecNew);

        // compute residual partial using finite-difference
        VecAXPY(resVec, -1.0, resVecRef);
        VecScale(resVec, rDeltaValue);

        // D4 debug: colored resVec at the probe row for the probe state's color
        label d4ProbeHit = 0;
        if (getenv("D4_DEBUG_SINGLEFD") != nullptr)
        {
            const PetscInt J = 3000;
            const PetscInt I = 23372;
            const PetscScalar* cArr;
            VecGetArrayRead(daJacCon_.getJacConColor(), &cArr);
            PetscScalar cJ = cArr[J];
            VecRestoreArrayRead(daJacCon_.getJacConColor(), &cArr);
            if (color == label(cJ))
            {
                d4ProbeHit = 1;
                PetscScalar v = 0.0;
                VecGetValues(resVec, 1, &I, &v);
                Info << "D4_DEBUG_SINGLEFD colored resVec[23372]/delta (color "
                     << color << ") = " << v << endl;
            }
        }

        // compute the colored coloumn and assign resVec to jacMat
        daJacCon_.calcColoredColumns(color, coloredColumn);
        this->setPartDerivMat(
            resVec, coloredColumn, transposed, jacMat, jacLowerBound,
            fdStepScaleAllArr);

        // D4 P3 scatter probe: MUST run after calcColoredColumns. Checks which
        // rows of the color-loop FD response actually get assigned to state
        // 3000's column versus dropped (-1) or aliased to another state.
        if (d4ProbeHit)
        {
            const PetscInt J = 3000;
            const PetscScalar* colArr;
            VecGetArrayRead(coloredColumn, &colArr);
            const PetscScalar* cArr;
            VecGetArrayRead(daJacCon_.getJacConColor(), &cArr);
            label nStatesInColor = 0;
            PetscInt IstartC, IendC;
            VecGetOwnershipRange(daJacCon_.getJacConColor(), &IstartC, &IendC);
            for (PetscInt j = IstartC; j < IendC; j++)
            {
                if (label(cArr[j - IstartC]) == color)
                {
                    nStatesInColor++;
                }
            }
            VecRestoreArrayRead(daJacCon_.getJacConColor(), &cArr);
            Info << "D4_DEBUG_SINGLEFD color " << color
                 << " nStatesInColor=" << nStatesInColor << endl;
            const PetscInt probeRows[6] = {3000, 23372, 23456, 23463,
                                               23386, 45947};
            for (label pi = 0; pi < 6; pi++)
            {
                const PetscInt Ii = probeRows[pi];
                PetscScalar vr = 0.0;
                VecGetValues(resVec, 1, &Ii, &vr);
                Info << "D4_DEBUG_SINGLEFD row " << Ii
                     << " resVec/delta=" << vr
                     << " coloredColumn=" << colArr[Ii] << endl;
            }
            label tAssigned = 0, tNonzero = 0, tDropped = 0, tAliased = 0;
            PetscScalar tMaxDropped = 0.0, tMaxAliased = 0.0;
            for (PetscInt Ii = 22372; Ii < 27965; Ii++)
            {
                PetscScalar vr = 0.0;
                VecGetValues(resVec, 1, &Ii, &vr);
                if (vr != 0.0)
                {
                    tNonzero++;
                    if (colArr[Ii] == J)
                    {
                        tAssigned++;
                    }
                    else if (colArr[Ii] < 0)
                    {
                        tDropped++;
                        if (PetscAbsScalar(vr) > tMaxDropped)
                        {
                            tMaxDropped = PetscAbsScalar(vr);
                        }
                    }
                    else
                    {
                        tAliased++;
                        if (PetscAbsScalar(vr) > tMaxAliased)
                        {
                            tMaxAliased = PetscAbsScalar(vr);
                        }
                    }
                }
            }
            Info << "D4_DEBUG_SINGLEFD T-block: resVec nonzero=" << tNonzero
                 << " assigned-to-3000=" << tAssigned
                 << " dropped=" << tDropped
                 << " aliased-to-other=" << tAliased
                 << " maxDroppedVal=" << tMaxDropped
                 << " maxAliasedVal=" << tMaxAliased << endl;
            // k-block rows [45744,50337) and U-block diag check
            label kAssigned = 0, kNonzero = 0, kDropped = 0, kAliased = 0;
            for (PetscInt Ii = 45744; Ii < 50337; Ii++)
            {
                PetscScalar vr = 0.0;
                VecGetValues(resVec, 1, &Ii, &vr);
                if (vr != 0.0)
                {
                    kNonzero++;
                    if (colArr[Ii] == J) kAssigned++;
                    else if (colArr[Ii] < 0) kDropped++;
                    else kAliased++;
                }
            }
            Info << "D4_DEBUG_SINGLEFD k-block: resVec nonzero=" << kNonzero
                 << " assigned-to-3000=" << kAssigned
                 << " dropped=" << kDropped
                 << " aliased-to-other=" << kAliased << endl;
            VecRestoreArrayRead(coloredColumn, &colArr);
        }
    }

    // release the FD step scale vectors
    VecRestoreArrayRead(fdStepScaleAll, &fdStepScaleAllArr);
    VecScatterDestroy(&fdStepScatter);
    VecDestroy(&fdStepScaleAll);
    VecDestroy(&fdStepScale);

    // call masterFunction again to reset the wVec to OpenFOAM field
    daResidual.masterFunction(mOptions, xvVec, wVec, resVecRef);

    MatAssemblyBegin(jacMat, MAT_FINAL_ASSEMBLY);
    MatAssemblyEnd(jacMat, MAT_FINAL_ASSEMBLY);

    if (daOption_.getOption<label>("debug"))
    {
        daIndex_.printMatChars(jacMat);
    }
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
