#!/usr/bin/env python3
"""Phase D4 gate G5: dJ/dalpha for the alphaJet input via the ADR reverse
unsteady adjoint.

The forward-mode (ADF) reference diverged exponentially (~step 65 of 960;
see /workspace/logs/g4_adf.log: per-step ADF-Deriv grows 0.44 -> 1e30), so
the AD number for G5 comes from the reverse sweep instead -- the machinery
G3 validated (checkpoint replay + getdFScaling) and the mode the audit's
"ADR support" claim is about.

This mirrors dafoam/mphys/mphys_dafoam.py class DASolverUnsteady
compute_jacvec_product (reverse branch) for a single input, single output
and unit seed, standalone without OpenMDAO:

    dJ/dalpha = sum_n [ dFScaling_n * (dF/dalpha)_n  -  (dR/dalpha)_n^T psi_n ]

where psi_n solves the per-step adjoint equation

    (dF/dW)_n * dFScaling_n = dRdW_n^T psi_n + dRdWOld^T psi_{n+1}

(plus the oldOld term for 2nd-order ddt), and every product is a
calcJacTVecProduct VJP on tape.

Differences from mphys (deliberate):
  * every call goes to solverAD: the original double bindings are
    constructed but not initialized under the union ADR env (G1 fix), so
    pyDAFoam helpers that touch self.solver (readStateVars, getStates,
    evalFunctions, set_solver_input) are replaced by direct solverAD calls,
    exactly like d4_g3_replay.py.
  * adjEqnSolMethod = Krylov on the *explicit* operator (approved route B).
    DASolver::solveAdjointFP is a fatal stub for DAContrailFoam
    (DASolver.C:3707 "Child class not implemented!"), which is why the
    previous adjEqnSolMethod="fixedPoint" wiring aborted with EXIT=134
    (logs/g5_rev_coarse.log).  Each step therefore assembles
    [dR/dW]^T with da.solverAD.calcdRdWT(0, mat) -- the same operator as
    full_pc.bin (isPC=0: primal discretisation, no maxResConLv4JacPCMat
    reduction) -- and solves (dRdW_n^T) psi = dFdW_n in petsc4py GMRES.
    No matrix-free shell matvec is used anywhere, so the documented tape
    ordering (generic calcJacTVecProduct calls before any shell use) holds
    vacuously; calcJacTVecProduct re-records its own tape per call
    (DASolver.C globalADTape_.reset()), and calcdRdWT restores the state
    fields (DAPartDeriv.C, final masterFunction call) -- asserted below.

Route-B configuration (env, all optional):
    D4_G5_PC       asm | jacobi | none        (default asm: ASM+overlap3+ILU2)
    D4_G5_SCALE    rowcol | raw               (default rowcol: Dr A Dc scaling)
    D4_G5_RTOL     float                      (default 1e-12)
    D4_G5_MAXIT    int                        (default 5000)
    D4_G5_TRUETOL  float  acceptance on ||A psi - b|| / ||b|| (default 1e-8)
    D4_G5_STEPS    int  0 = full sweep; k = first k steps only
                       (partial runs write g5_adr_reverse_partial.txt and
                        never clobber the gated g5_adr_reverse.txt)
    D4_G5_REFRESH  int  operator rebuild interval in steps (default 1 =
                         exact; >1 is an approximation and is reported to
                         g5_adr_reverse_refresh.txt, never to the gate file)
    D4_G5_CHUNK    int  0 = unlimited; k = run at most k reverse steps in
                        this session, then checkpoint and stop.  The gate
                        file g5_adr_reverse.txt is written only when the
                        sweep actually reaches n=1.
    D4_G5_RESUME   int  1 = continue from D4_G5_CKPT.  A fresh process
                        starts with op_count=REFRESH, so the first resumed
                        step rebuilds the operator -- identical behaviour
                        for the gated REFRESH=1 configuration.
    D4_G5_CKPT     path checkpoint file (default OUT/g5_adr_reverse.ckpt.npz)
    D4_G5_OUT      path result directory (default /workspace/logs); exists
                        so validation runs cannot clobber gated artefacts

Run under the union ADR env (default mode ADR):
    D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python scripts/d4_g5_adr_reverse.py <caseDir>
"""
import os
import sys
import time

import numpy as np
from petsc4py import PETSc

from dafoam import PYDAFOAM
from d4_g1_adr_init import patch_adr_union_path

FUNC = "meanTOutlet"
INPUT_NAME = "alphaJet"
INPUT_TYPE = "patchVar"
ALPHA = 1.0
SEED = 1.0
OUT = os.environ.get("D4_G5_OUT", "/workspace/logs")


def _env(name, default):
    return os.environ.get(name, default)


PC_MODE = _env("D4_G5_PC", "asm")
SCALE_MODE = _env("D4_G5_SCALE", "rowcol")
RTOL = float(_env("D4_G5_RTOL", "1.0e-12"))
MAXIT = int(_env("D4_G5_MAXIT", "5000"))
TRUE_REL_TOL = float(_env("D4_G5_TRUETOL", "1.0e-8"))
STEPS_LIMIT = int(_env("D4_G5_STEPS", "0"))
REFRESH = int(_env("D4_G5_REFRESH", "1"))
CHUNK = int(_env("D4_G5_CHUNK", "0"))
RESUME = int(_env("D4_G5_RESUME", "0"))
CKPT = _env("D4_G5_CKPT", os.path.join(OUT, "g5_adr_reverse.ckpt.npz"))


def rss_mb():
    try:
        with open("/proc/self/status") as fh:
            for line in fh:
                if line.startswith("VmRSS:"):
                    return int(line.split()[1]) / 1024.0
    except OSError:
        return -1.0
    return -1.0


def save_ckpt(path, n_next, total, psi0, psi00, psi00buf, op_count, n_steps,
              ddt_order):
    """Atomic checkpoint of the reverse-sweep recursion state (see docstring)."""
    tmp = path + ".tmp.npz"
    np.savez(tmp, n_next=np.int64(n_next), total=np.float64(total),
             psi0=psi0, psi00=psi00, psi00buf=psi00buf,
             op_count=np.int64(op_count), n_steps=np.int64(n_steps),
             ddt_order=np.int64(ddt_order))
    os.replace(tmp, path)


def read_states(da, time_val, delta_t):
    """d4_g3_replay.py pattern: load t, t-dt, t-2dt state levels (solverAD only)."""
    da.solverAD.readStateVars(time_val, 0)
    da.solverAD.readStateVars(time_val - delta_t, 1)
    da.solverAD.readStateVars(time_val - 2 * delta_t, 2)


def get_states(da, n_local):
    states = np.zeros(n_local, dtype=np.float64)
    da.solverAD.getOFFields(states)
    return states


def col_norms(ia, ja, aa):
    n = len(ia) - 1
    cn = np.sqrt(np.bincount(ja.astype(np.int64), weights=aa * aa,
                              minlength=n))
    rn = np.sqrt(np.bincount(
        np.repeat(np.arange(n, dtype=np.int64), np.diff(ia)),
        weights=aa * aa, minlength=n))
    return rn, cn


def unit_scale(v):
    m = np.median(v[v > 0])
    v = np.where(v > 0, v, m)
    v = np.clip(v, m / 1e12, m * 1e12)
    return m / v


class RouteBSolver(object):
    """Explicit (dR/dW)^T + GMRES: the approved G5 solve route B.

    Assembles the operator with da.solverAD.calcdRdWT(0, mat) and owns the
    PETSc Mat/KSP.  The previous fixed-point wiring (solveAdjointFP) is a
    fatal stub for DAContrailFoam, so it can never produce psi.
    """

    def __init__(self, da, n_local):
        self.da = da
        self.n = n_local
        self.A = None
        self.op = None
        self.ksp = None
        self.dr = None
        self.dc = None
        self.hist = []

    def assemble(self):
        self.destroy()
        s0 = get_states(self.da, self.n)
        self.A = PETSc.Mat().create(PETSc.COMM_WORLD)
        t0 = time.time()
        self.da.solverAD.calcdRdWT(0, self.A)
        s1 = get_states(self.da, self.n)
        dmax = float(np.max(np.abs(s1 - s0)))
        print("REV: dRdWT assembled %.1fs nnz=%d states_dmax=%.3e"
              % (time.time() - t0, int(self.A.getInfo()["nz_used"]), dmax),
              flush=True)
        restore_tol = 1e-12 * max(1.0, float(np.max(np.abs(s0))))
        if dmax > restore_tol:
            raise RuntimeError(
                "calcdRdWT left the state fields perturbed "
                "(dmax=%.3e > %.3e); refusing to continue" % (dmax, restore_tol))
        self._setup_ksp()

    def _setup_ksp(self):
        A = self.A
        op = A
        self.dr = None
        self.dc = None
        if SCALE_MODE == "rowcol":
            ia, ja, aa = A.getValuesCSR()
            rn, cn = col_norms(ia, ja, aa)
            dr = unit_scale(rn)
            dc = unit_scale(cn)
            rowidx = np.repeat(np.arange(len(ia) - 1, dtype=np.int64),
                               np.diff(ia))
            vals = aa * dr[rowidx] * dc[ja.astype(np.int64)]
            op = PETSc.Mat().createAIJ(size=A.getSize(), csr=(ia, ja, vals),
                                        comm=PETSc.COMM_WORLD)
            op.assemblyBegin()
            op.assemblyEnd()
            self.dr = dr
            self.dc = dc
            del ia, ja, aa, vals, rowidx
        self.op = op

        ksp = PETSc.KSP().create(PETSc.COMM_WORLD)
        ksp.setOperators(op, op)
        ksp.setType("gmres")
        ksp.setGMRESRestart(100)
        ksp.setTolerances(rtol=RTOL, atol=1.0e-16, max_it=MAXIT)
        ksp.setNormType(PETSc.KSP.NormType.UNPRECONDITIONED)
        try:
            ksp.setPCSide("right")
        except Exception:                                  # noqa: BLE001
            pass
        hist = self.hist
        del hist[:]

        def mon(_k, its, rnorm):
            if its % 50 == 0:
                hist.append((its, rnorm))

        ksp.setMonitor(mon)
        pc = ksp.getPC()
        if PC_MODE == "asm":
            pc.setType("asm")
            pc.setASMOverlap(3)
            pc.setUp()
            got = pc.getASMSubKSP()
            sub = got[2] if isinstance(got, tuple) else got
            for sk in sub:
                sk.setType("preonly")
                spc = sk.getPC()
                spc.setType("ilu")
                spc.setFactorSolverType("petsc")
                spc.setFactorOrdering("rcm")
                spc.setFactorLevels(2)
        elif PC_MODE == "jacobi":
            pc.setType("jacobi")
        else:
            pc.setType("none")
        self.ksp = ksp

    def solve(self, b, x):
        """Solve A x = b.  Returns (fail, its, reason, true_rel)."""
        if self.A is None:
            raise RuntimeError("operator not assembled")
        rhs = b
        if SCALE_MODE == "rowcol":
            rhs = b.duplicate()
            rhs.setArray(np.asarray(b.getArray()) * self.dr)
        x.zeroEntries()
        del self.hist[:]
        self.ksp.setInitialGuessNonzero(False)
        self.ksp.solve(rhs, x)
        reason = self.ksp.getConvergedReason()
        its = self.ksp.getIterationNumber()
        if SCALE_MODE == "rowcol":
            x.setArray(np.asarray(x.getArray()) * self.dc)
        r = b.duplicate()
        self.A.mult(x, r)
        r.axpy(-1.0, b)                                   # r = A x - b
        bn = b.norm()
        true_rel = r.norm() / bn if bn > 0 else float("inf")
        r.destroy()
        if rhs is not b:
            rhs.destroy()
        fail = 0
        if reason <= 0 or its >= MAXIT:
            fail = 1
        elif not (true_rel <= TRUE_REL_TOL):
            fail = 2
        return fail, its, reason, true_rel

    def destroy(self):
        for handle in (self.ksp, self.op, self.A):
            if handle is not None:
                handle.destroy()
        self.ksp = None
        self.op = None
        self.A = None


def make_options():
    return {
        "solverName": "DAContrailFoam",
        "unsteadyAdjoint": {
            "mode": "timeAccurate",
            "reduceIO": True,
            "PCMatPrecomputeInterval": 100,
            "PCMatUpdateInterval": 1,
            "readZeroFields": 1,
        },
        "function": {
            FUNC: {
                # G5 case-spec v2: volume-mean T (key unchanged so FUNC and
                # the canonical analysis regex stay valid; see d4_g4_run.py)
                "type": "variableVolSum",
                "source": "boxToCell",
                "min": [-0.31, -0.31, -0.01],
                "max": [0.31, 0.31, 0.81],
                "varName": "T",
                "varType": "scalar",
                "index": 0,
                "multiplyVol": 1,
                # scale = 1/Vtot (Vtot=0.2243010757630083, probe_lz08);
                # divByTotalVol avoided (divides by 1+sumV, see
                # DAFunctionVariableVolSum.C:60)
                "divByTotalVol": 0,
                "scale": 4.458293374645151,
                "timeOp": "average",
                "nStepsFrac": 1.0,
            }
        },
        "inputInfo": {
            INPUT_NAME: {
                "type": INPUT_TYPE,
                "varName": INPUT_NAME,
                "varType": "scalar",
                "patches": ["inlet"],
                "components": ["solver"],
            }
        },
        "adjEqnSolMethod": "Krylov",
        "useAD": {"mode": "reverse", "dvName": "None", "seedIndex": -9999},
        # DAContrailFoam species residuals are absent from pyDAFoam's default
        # maxResConLv4JacPCMat and calcdRdWT fatal-errors without them
        # ("H2ORes not found in maxResConLv4JacPCMat")
        "maxResConLv4JacPCMat": {
            "pRes": 2,
            "phiRes": 1,
            "URes": 2,
            "TRes": 2,
            "nuTildaRes": 2,
            "kRes": 2,
            "epsilonRes": 2,
            "omegaRes": 2,
            "p_rghRes": 2,
            "DRes": 2,
            "gammaIntRes": 2,
            "ReThetatRes": 2,
            "alpha.waterRes": 2,
            "O2Res": 2,
            "CO2Res": 2,
            "H2ORes": 2,
        },
        # pyDAFoam's default list omits the DAContrailFoam species residuals;
        # the DAMacroFunctions normalizeResiduals macro then volume-weights
        # (x mesh.V()) ONLY those rows, giving inconsistent dRdWTPC/KSP row
        # scaling between equations ("We should normalize all residuals!").
        "normalizeResiduals": [
            "URes",
            "pRes",
            "p_rghRes",
            "nuTildaRes",
            "phiRes",
            "TRes",
            "DRes",
            "kRes",
            "omegaRes",
            "epsilonRes",
            "alpha.waterRes",
            "O2Res",
            "CO2Res",
            "H2ORes",
        ],
    }


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 1
    case = sys.argv[1]
    os.chdir(case)
    print("REV: case=%s" % case, flush=True)

    patch_adr_union_path()
    options = make_options()

    t0 = time.time()
    da = PYDAFOAM(options=options)
    print("REV: INIT_OK (%.1fs, ADR union path, adjEqnSolMethod=%s, "
          "pc=%s scale=%s rtol=%.1e truetol=%.1e refresh=%d)"
          % (time.time() - t0, options["adjEqnSolMethod"], PC_MODE,
             SCALE_MODE, RTOL, TRUE_REL_TOL, REFRESH), flush=True)

    da.setPrimalInitialConditions()
    da.setPrimalBoundaryConditions()

    # apply the input value (reverse seeds are zero) and push it into 0/U
    da.solverAD.setSolverInput(
        INPUT_NAME, INPUT_TYPE, 1,
        np.array([ALPHA], dtype=np.float64),
        np.zeros(1, dtype=np.float64))
    da.solverAD.updateBoundaryConditions("U", "vector")
    print("REV: input applied %s=%.17g (value only, reverse seed 0)"
          % (INPUT_NAME, ALPHA), flush=True)

    t0 = time.time()
    fail = da.solverAD.solvePrimal()
    print("REV: primalFail=%s elapsed=%.1fs" % (fail, time.time() - t0),
          flush=True)
    if fail != 0:
        print("REV: FAIL (primal returned nonzero)", flush=True)
        return 2

    j_adr = float(da.solverAD.getTimeOpFuncVal(FUNC))
    print("REV: J(ADR primal)=%.17g rss=%.0fMB" % (j_adr, rss_mb()),
          flush=True)

    # ---- reverse sweep (mirror of mphys DASolverUnsteady.compute_jacvec_product)
    # getDeltaT/getEndTime are FatalError-blocked on the AD bindings
    # (DASolvers.H:451/462 "should not call this func in AD mode!"); mphys
    # reads them from the original double instance, which we do not initialize
    # (G1 fix).  Parse them from controlDict instead -- fixed dt, start 0.
    import re
    with open(os.path.join(case, "system", "controlDict")) as fh:
        cd = fh.read()
    delta_t = float(re.search(r"(?m)^deltaT\s+([^;]+);", cd).group(1))
    end_time = float(re.search(r"(?m)^endTime\s+([^;]+);", cd).group(1))
    start_time = float(re.search(r"(?m)^startTime\s+([^;]+);", cd).group(1))
    end_time_index = round((end_time - start_time) / delta_t)
    n_local = int(da.solverAD.getNLocalAdjointStates())
    ddt_order = int(da.solverAD.getDdtSchemeOrder())
    print("REV: sweep start: steps=%d ddt=%d nLocalStates=%d"
          % (end_time_index, ddt_order, n_local), flush=True)

    da.solverAD.updateStateBoundaryConditions()
    da.solverAD.calcPrimalResidualStatistics("calc")
    print("REV: residual stats done rss=%.0fMB" % rss_mb(), flush=True)
    da.solverAD.setTime(end_time, end_time_index)
    read_states(da, end_time, delta_t)
    print("REV: end-time states loaded rss=%.0fMB" % rss_mb(), flush=True)

    # seed vector for the scalar (serial) function output
    f_seed = np.array([SEED], dtype=np.float64)
    alpha_in = np.array([ALPHA], dtype=np.float64)

    dRdW0TPsi = np.zeros(n_local, dtype=np.float64)
    dRdW00TPsi = np.zeros(n_local, dtype=np.float64)
    dRdW00TPsiBuffer = np.zeros(n_local, dtype=np.float64)
    dFdWArray = np.zeros(n_local, dtype=np.float64)
    psiArray = np.zeros(n_local, dtype=np.float64)
    tempdFdW = np.zeros(n_local, dtype=np.float64)
    tempdFdX = np.zeros(1, dtype=np.float64)
    dRdXTPsi = np.zeros(1, dtype=np.float64)

    dFdW = PETSc.Vec().create(PETSc.COMM_WORLD)
    dFdW.setSizes((n_local, PETSc.DECIDE), bsize=1)
    dFdW.setFromOptions()
    dFdW.zeroEntries()
    psi = dFdW.duplicate()
    psi.zeroEntries()

    solver = RouteBSolver(da, n_local)
    op_count = REFRESH

    total = 0.0
    adjoint_fail = 0
    sweep_t0 = time.time()
    n_steps = end_time_index
    sweep_stop = 1
    if STEPS_LIMIT > 0:
        sweep_stop = max(1, end_time_index - STEPS_LIMIT + 1)
    partial = sweep_stop > 1
    if partial:
        print("REV: PARTIAL sweep (D4_G5_STEPS=%d, n=%d..%d); result file "
              "is g5_adr_reverse_partial.txt" % (STEPS_LIMIT, n_steps,
                                                 sweep_stop), flush=True)

    start_n = end_time_index
    if RESUME:
        if not os.path.exists(CKPT):
            print("REV: FATAL D4_G5_RESUME=1 but no checkpoint at %s" % CKPT,
                  flush=True)
            return 4
        with np.load(CKPT) as ck:
            if int(ck["n_steps"]) != n_steps or int(ck["ddt_order"]) != ddt_order:
                print("REV: FATAL checkpoint %s belongs to a different sweep "
                      "(n_steps=%d vs %d, ddt=%d vs %d)"
                      % (CKPT, int(ck["n_steps"]), n_steps,
                         int(ck["ddt_order"]), ddt_order), flush=True)
                return 4
            start_n = int(ck["n_next"])
            total = float(ck["total"])
            dRdW0TPsi[:] = ck["psi0"]
            dRdW00TPsi[:] = ck["psi00"]
            dRdW00TPsiBuffer[:] = ck["psi00buf"]
        if not sweep_stop <= start_n <= n_steps:
            print("REV: FATAL checkpoint next step %d outside the sweep "
                  "range [%d, %d]" % (start_n, sweep_stop, n_steps),
                  flush=True)
            return 4
        if REFRESH != 1:
            print("REV: WARN chunk boundary rebuilds the operator; "
                  "D4_G5_REFRESH=%d is not a gated result" % REFRESH,
                  flush=True)
        print("REV: RESUME from n=%d of %d total=%.17g ckpt=%s"
              % (start_n, n_steps, total, CKPT), flush=True)
    elif os.path.exists(CKPT):
        print("REV: FATAL stale checkpoint %s present; remove it or run with "
              "D4_G5_RESUME=1" % CKPT, flush=True)
        return 4
    if CHUNK > 0:
        print("REV: CHUNK session limit=%d steps (start n=%d)"
              % (CHUNK, start_n), flush=True)

    steps_done = 0
    stopped_by_chunk = False
    last_n = None
    for n in range(start_n, sweep_stop - 1, -1):
        time_val = n * delta_t
        da.solverAD.setTime(time_val, n)
        read_states(da, time_val, delta_t)

        d_f_scaling = float(da.solverAD.getdFScaling(FUNC, n - 1))

        states = get_states(da, n_local)
        dFdWArray[:] = 0.0
        da.solverAD.calcJacTVecProduct(
            "states", "stateVar", states, FUNC, "function",
            f_seed, tempdFdW)
        dFdWArray += tempdFdW * d_f_scaling
        if n == start_n:
            print("REV: state->func VJP done rss=%.0fMB" % rss_mb(),
                  flush=True)

        if ddt_order == 1:
            dFdWArray -= dRdW0TPsi
        else:
            dFdWArray -= dRdW0TPsi
            dFdWArray -= dRdW00TPsi
            dRdW00TPsi[:] = dRdW00TPsiBuffer

        da.arrayVal2Vec(dFdWArray, dFdW)

        # ---- approved route B: explicit (dRdW_n)^T + Krylov --------------
        if op_count >= REFRESH:
            if REFRESH > 1 and n == start_n:
                print("REV: WARN D4_G5_REFRESH=%d reuses a stale operator; "
                      "not a gated result", flush=True)
            solver.assemble()
            op_count = 0
        op_count += 1

        if n == start_n:
            print("REV: entering Krylov solve rss=%.0fMB" % rss_mb(),
                  flush=True)
        adjoint_fail, k_its, k_reason, k_true = solver.solve(dFdW, psi)
        if n == start_n or adjoint_fail:
            print("REV: Krylov step=%d reason=%d its=%d trueRel=%.3e "
                  "rss=%.0fMB"
                  % (n, k_reason, k_its, k_true, rss_mb()), flush=True)
            if solver.hist:
                print("REV: ksp curve %s"
                      % " ".join("%d:%.3e" % (i, r)
                                 for i, r in solver.hist), flush=True)
        if adjoint_fail > 0:
            print("REV: adjointFail=%s at step %d (t=%.6g) trueRel=%.3e "
                  "(tol %.1e)"
                  % (adjoint_fail, n, time_val, k_true, TRUE_REL_TOL),
                  flush=True)
            break

        # input total derivative: dFdX * scaling - dRdX^T psi
        da.solverAD.calcJacTVecProduct(
            INPUT_NAME, INPUT_TYPE, alpha_in, FUNC, "function",
            f_seed, tempdFdX)
        d_fd_x = float(tempdFdX[0]) * d_f_scaling

        da.vecVal2Array(psi, psiArray)
        da.solverAD.calcJacTVecProduct(
            INPUT_NAME, INPUT_TYPE, alpha_in, "residual", "residual",
            psiArray, dRdXTPsi)
        total += d_fd_x - float(dRdXTPsi[0])

        da.solverAD.calcdRdWOldTPsiAD(1, psiArray, dRdW0TPsi)
        if ddt_order == 2:
            da.solverAD.calcdRdWOldTPsiAD(2, psiArray, dRdW00TPsiBuffer)

        if n % 50 == 0 or n == 1:
            print("REV: step %d/%d t=%.6g dFScaling=%.6g partial_total=%.17g "
                  "rss=%.0fMB (%.1fs elapsed)"
                  % (n, n_steps, time_val, d_f_scaling, total, rss_mb(),
                     time.time() - sweep_t0), flush=True)

        last_n = n
        steps_done += 1
        if CHUNK > 0 and steps_done >= CHUNK and n > 1:
            stopped_by_chunk = True
            break

    solver.destroy()
    if adjoint_fail > 0:
        print("REV: FAIL (adjoint solve failed)", flush=True)
        return 3

    elapsed = time.time() - sweep_t0
    print("REV: SWEEP_DONE elapsed=%.1fs" % elapsed, flush=True)
    if stopped_by_chunk:
        partial = True
        n_next = last_n - 1
        save_ckpt(CKPT, n_next, total, dRdW0TPsi, dRdW00TPsi,
                  dRdW00TPsiBuffer, op_count, n_steps, ddt_order)
        print("REV: CHUNK checkpointed n_next=%d of %d session_steps=%d "
              "dJ/dalpha_so_far=%.17g ckpt=%s"
              % (n_next, n_steps, steps_done, total, CKPT), flush=True)
    if not partial and last_n != 1:
        print("REV: FATAL sweep stopped at n=%s without reaching n=1"
              % last_n, flush=True)
        return 4
    if partial:
        n_done = STEPS_LIMIT if STEPS_LIMIT > 0 else n_steps - last_n + 1
        print("REV: PARTIAL dJ/dalpha(%d of %d steps)=%.17g"
              % (n_done, n_steps, total), flush=True)
        out_name = "g5_adr_reverse_partial.txt"
    elif REFRESH != 1:
        print("REV: dJ/dalpha(refresh=%d, approximate)=%.17g"
              % (REFRESH, total), flush=True)
        out_name = "g5_adr_reverse_refresh.txt"
    else:
        print("REV: dJ/dalpha=%.17g" % total, flush=True)
        out_name = "g5_adr_reverse.txt"
    with open(os.path.join(OUT, out_name), "w") as fh:
        fh.write("dJ/dalpha=%.17g\nJ=%.17g\nsteps=%d\n"
                 "adjEqnSolMethod=Krylov\npc=%s\nscale=%s\nrtol=%.1e\n"
                 "truetol=%.1e\nrefresh=%d\npartial=%d\n"
                 % (total, j_adr, n_steps, PC_MODE, SCALE_MODE, RTOL,
                    TRUE_REL_TOL, REFRESH, int(partial)))
    if not partial and os.path.exists(CKPT):
        os.remove(CKPT)
        print("REV: checkpoint removed %s (sweep complete)" % CKPT,
              flush=True)
    print("REV: DONE", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
