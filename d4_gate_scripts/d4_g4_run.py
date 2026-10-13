#!/usr/bin/env python3
"""Phase D4 G4/G5 run driver: one primal run with the alphaJet input.

Two modes, both using the *same* input mechanism (DAInputPatchVar writing the
patch value of 0/alphaJet, which the inlet codedFixedValue BC in 0/U turns
into jetVal = 96.4 * alphaJet):

  --mode adf     forward-mode ADF primal at alpha = 1.0 with seed 1 on
                 alphaJet; evalFunctions returns dJ/d(alpha) (getTimeOpFuncVal
                 returns funcVal.getGradient() under CODI_ADF).  The per-step
                 log also carries the "ADF-Deriv:" running gradient.

  --mode double  original (double) primal at alpha = 1 + h; evalFunctions
                 returns J.  AD initialization is bypassed entirely
                 (_initSolver_original_only), so only the unsuffixed libs are
                 loaded -- this is the D3 driver pattern.

Run under the matching env:
    D4_AD_MODE=ADF d4_adr_env.sh python d4_g4_run.py CASE --mode adf
    d4_orig_env.sh python d4_g4_run.py CASE --mode double --h 0.01
"""
import argparse
import os
import sys

import numpy as np


def _initSolver_original_only(self):
    """Original double-mode bindings only: no ADR/ADF imports, no AD libs."""
    if self.solverInitialized == 1:
        raise RuntimeError("_initSolver called twice")
    solverName = self.getOption("solverName")
    solverArg = solverName + " -python " + self.parallelFlag
    from dafoam.libs.pyDASolvers import pyDASolvers
    self.solver = pyDASolvers(solverArg.encode(), self.options)
    self.solverAD = self.solver
    self.solver.initSolver()
    self.solverInitialized = 1


def _patch_adf_union_path(PYDAFOAM):
    """ADF-mode init: the proven G1 union-path pattern (scripts/
    d4_g1_adr_init.py) with ADR -> ADF.

    Why stock _initSolver cannot be used: it initializes the *original*
    double bindings first, and under the ADF env that instance runtime-
    compiles the coded BCs with the unpatched v2506 codedFixedValue
    (unsuffixed -lOpenFOAM/-lfiniteVolume/-lmeshTools) into the ADF
    dynamicCode platform dir, where those names do not exist -> link
    failure (g4_adf.log).  G1 avoided exactly this by constructing but not
    initializing the original bindings.

    Beyond the link issue, both instances would also share the case's
    dynamicCode/ directory with identical SHA1 library names, so whichever
    compiles first would be cross-loaded by the other (double ABI into an
    AD instance).  One instance per process removes the whole class of
    problem: self.solver is aliased to the ADF bindings so every pyDAFoam
    entry point (set_solver_input, setPrimal*, deletePrevPrimalSolTime)
    hits the ADF instance.
    """
    orig_read_mesh_info = PYDAFOAM._readMeshInfo

    def _readMeshInfo(self):
        if getattr(self, "_meshInfoDone", False):
            return
        orig_read_mesh_info(self)
        self._meshInfoDone = True

    def _initSolver(self):
        if self.solverInitialized == 1:
            raise RuntimeError("_initSolver called twice")
        solverName = self.getOption("solverName")
        solverArg = solverName + " -python " + self.parallelFlag
        from dafoam.libs.ADF.pyDASolvers import pyDASolvers as pyDASolversAD
        self.solverAD = pyDASolversAD(solverArg.encode(), self.options)
        self.solver = self.solverAD
        # pyofm mesh read must precede the AD initSolver (G1 finding)
        self._readMeshInfo()
        print("ADF: pyofm mesh read done BEFORE ADF initSolver", flush=True)
        self.solverAD.initSolver()
        print("ADF: initSolver done", flush=True)
        self.solverInitialized = 1

    def _setPrimalInitialConditions(self, printInfo=1, printInfoAD=0):
        self.solverAD.setPrimalInitialConditions(printInfoAD)
        self.solverAD.getInitStateVals(printInfoAD)

    def _setPrimalBoundaryConditions(self, printInfo=1, printInfoAD=0):
        self.solverAD.setPrimalBoundaryConditions(printInfoAD)

    PYDAFOAM._readMeshInfo = _readMeshInfo
    PYDAFOAM._initSolver = _initSolver
    PYDAFOAM.setPrimalInitialConditions = _setPrimalInitialConditions
    PYDAFOAM.setPrimalBoundaryConditions = _setPrimalBoundaryConditions


def _refresh_inlet_bc(da, tag):
    """Re-evaluate the 0/U inlet coded BC on every live solver instance.

    Two purposes: (1) before set_solver_input this is the bootstrap that
    guarantees the BC's lazy create-if-missing block has registered
    alphaJet; (2) after set_solver_input it pushes the (seeded) alphaJet
    patch value into 0/U's patch values -- the solvePrimal time loop never
    calls U.correctBoundaryConditions() itself, so without this the input
    would never reach the momentum equations.
    """
    seen = set()
    touched = []
    for name in ("solverAD", "solver"):
        solver = getattr(da, name, None)
        if solver is None or id(solver) in seen:
            continue
        seen.add(id(solver))
        solver.updateBoundaryConditions("U", "vector")
        touched.append(name)
    print("RUN: inlet BC refresh (%s) on %s" % (tag, ",".join(touched)),
          flush=True)


def _input_info():
    return {
        "alphaJet": {
            "type": "patchVar",
            "varName": "alphaJet",
            "varType": "scalar",
            "patches": ["inlet"],
            "components": ["solver"],
        }
    }


def _mean_t_outlet_function(n_steps_frac):
    # G5 case-spec v2 (2026-10-13): volume-mean T (VariableVolSum with
    # divByTotalVol=1). The dict key stays "meanTOutlet" so the canonical
    # d4_g5_analysis.py log regex is unchanged; the quantity is no longer
    # the outlet-patch mean. With meanTOutlet (patchMean) and the 100-step
    # window, dJ/dalpha is structurally 0 (no causal path from the jet
    # inlet to the outlet within 1.25 ms), so G5 could never be evaluable.
    return {
        "meanTOutlet": {
            "type": "variableVolSum",
            "source": "boxToCell",
            "min": [-0.31, -0.31, -0.01],
            "max": [0.31, 0.31, 0.81],
            "varName": "T",
            "varType": "scalar",
            "index": 0,
            "multiplyVol": 1,
            # divByTotalVol is avoided: it divides by (1 + sum V)
            # (fencepost in DAFunctionVariableVolSum.C:60). scale = 1/Vtot
            # with Vtot = 0.2243010757630083 (checkMesh, probe_lz08) gives
            # the true volume mean.
            "divByTotalVol": 0,
            "scale": 4.458293374645151,
            "timeOp": "average",
            "nStepsFrac": n_steps_frac,
        }
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case")
    parser.add_argument("--mode", choices=["adf", "double"], required=True)
    parser.add_argument("--h", type=float, default=0.0,
                        help="relative alpha perturbation; alpha = 1 + h "
                             "(use 0 for the AD run: alpha = 1, seed = 1)")
    parser.add_argument("--nStepsFrac", type=float, default=1.0)
    parser.add_argument("--label", default="")
    parser.add_argument("--reduceIO", choices=["0", "1"], default="1",
                        help="unsteadyAdjoint.reduceIO (0 writes all "
                             "AUTO_WRITE fields, needed for restart tests)")
    args = parser.parse_args()

    tag = args.label or ("%s_h%g" % (args.mode, args.h))
    alpha = 1.0 + args.h
    os.chdir(args.case)

    options = {
        "solverName": "DAContrailFoam",
        "unsteadyAdjoint": {"mode": "timeAccurate",
                            "reduceIO": args.reduceIO == "1"},
        "function": _mean_t_outlet_function(args.nStepsFrac),
        "inputInfo": _input_info(),
    }

    import dafoam.pyDAFoam as pyDAFoamModule
    from dafoam import PYDAFOAM

    if args.mode == "double":
        pyDAFoamModule.PYDAFOAM._initSolver = _initSolver_original_only
    else:
        _patch_adf_union_path(pyDAFoamModule.PYDAFOAM)
        options["useAD"] = {"mode": "forward", "dvName": "alphaJet",
                            "seedIndex": 0}

    da = PYDAFOAM(options=options)
    print("RUN: INIT_OK label=%s mode=%s case=%s alpha=%.17g"
          % (tag, args.mode, args.case, alpha), flush=True)

    # PYDAFOAM.__init__ already ran setPrimalInitialConditions /
    # setPrimalBoundaryConditions.  Bootstrap the inlet BC (registers
    # alphaJet via the BC's lazy create-if-missing block), set the input,
    # then refresh the inlet BC so the seeded alphaJet value reaches 0/U's
    # patch values before solvePrimal.
    _refresh_inlet_bc(da, "bootstrap alphaJet registration")
    da.set_solver_input({"alphaJet": np.array([alpha], dtype=np.float64)})
    print("RUN: input set name=alphaJet value=%.17g seed=%d"
          % (alpha, 1 if args.mode == "adf" else 0), flush=True)
    _refresh_inlet_bc(da, "apply alphaJet to 0/U inlet")

    da()
    print("RUN: primalFail=%d" % da.primalFail, flush=True)
    if da.primalFail != 0:
        print("RUN: FAIL label=%s (primal returned nonzero)" % tag, flush=True)
        return 2

    funcs = {}
    da.evalFunctions(funcs)
    value = float(funcs["meanTOutlet"])
    if args.mode == "adf":
        # forward mode: getTimeOpFuncVal returns the gradient
        print("RUN: dJ/dalpha=%.17e label=%s" % (value, tag), flush=True)
    else:
        print("RUN: J=%.17e label=%s" % (value, tag), flush=True)
    print("RUN: DONE label=%s" % tag, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
