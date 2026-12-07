#!/usr/bin/env python3
"""Stage-A ADR primal runner: one ADR-path primal at alpha = 1 + h, report J.

Companion to the Stage-A short-window AD-vs-FD experiment (runbook
"Early termination and gate status, 2026-10-14"): the FD leg must
differentiate the same ADR-compiled discrete primal the reverse sweep
linearizes, so this driver reuses the exact init path of
d4_g5_adr_reverse.py (patch_adr_union_path + make_options +
setSolverInput + solvePrimal) minus the reverse sweep, with alpha
parameterized by --h.  The original-mode double driver (d4_g4_run.py
--mode double) loads the unsuffixed libs and is NOT same-build; the
ADF build is a different backend and previously diverged.

Self-check: at --h 0 the printed J must bitwise-reproduce the
"REV: J(ADR primal)=" line d4_g5_adr_reverse.py prints on the same
case and window.

Run under the union ADR env:
    D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python \
        scripts/d4_stageA_adr_primal.py CASE [--h 0.01] [--label ...]
"""
import argparse
import os
import sys

import numpy as np

from dafoam import PYDAFOAM
from d4_g1_adr_init import patch_adr_union_path
from d4_g5_adr_reverse import make_options, INPUT_NAME, INPUT_TYPE, FUNC


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("case")
    ap.add_argument("--h", type=float, default=0.0,
                    help="relative alpha perturbation; alpha = 1 + h")
    ap.add_argument("--label", default="")
    ap.add_argument("--reduceIO", choices=["0", "1"], default="1",
                    help="0 = full write (needed to build restartable "
                         "prefix time dirs: inert N2/alphat/nut are not "
                         "written under reduceIO=1, runbook T7 note)")
    args = ap.parse_args()
    alpha = 1.0 + args.h
    tag = args.label or ("adrprim_h%g" % args.h)
    os.chdir(args.case)

    patch_adr_union_path()
    options = make_options()
    options["unsteadyAdjoint"]["reduceIO"] = args.reduceIO == "1"
    da = PYDAFOAM(options=options)
    print("STAGEA: INIT_OK label=%s case=%s alpha=%.17g"
          % (tag, args.case, alpha), flush=True)

    da.setPrimalInitialConditions()
    da.setPrimalBoundaryConditions()
    da.solverAD.setSolverInput(
        INPUT_NAME, INPUT_TYPE, 1,
        np.array([alpha], dtype=np.float64),
        np.zeros(1, dtype=np.float64))
    da.solverAD.updateBoundaryConditions("U", "vector")
    print("STAGEA: input set name=%s value=%.17g (reverse seed 0)"
          % (INPUT_NAME, alpha), flush=True)

    fail = da.solverAD.solvePrimal()
    print("STAGEA: primalFail=%s" % fail, flush=True)
    if fail != 0:
        print("STAGEA: FAIL label=%s (primal returned nonzero)" % tag,
              flush=True)
        return 2
    j = float(da.solverAD.getTimeOpFuncVal(FUNC))
    print("RUN: J=%.17e label=%s" % (j, tag), flush=True)
    print("STAGEA: DONE label=%s" % tag, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
