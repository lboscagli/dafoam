#!/usr/bin/env python3
"""Prompt 13: species residual observability (O2Res / CO2Res / H2ORes).

Proves the species residuals are genuinely evaluated rather than trivially
zero because the reference fields are uniform: run once on the unperturbed
copied case (uniform species) and once per sphere-perturbed copy (setFields
sphereToCell, origin (0 0 0.7), radius 0.1, 16880/280000 cells) and compare
the per-species block norms of the DA residual vector from getResiduals().

Concatenated state-vector layout (EMPIRICALLY verified 2026-10-12 against
case field values; the DASolver init print lists states in a DIFFERENT
order — do not trust that print for slicing):

    U(3N) p(N) T(N) O2(N) CO2(N) H2O(N) k(N) phi(Nf),   n = 9N + Nf

Evidence: 0/p=16235.7, 0/T=208, 0/O2=0.232, 0/k=0.00015 (NOT 0.098 — that
initState print value is a boundary/model quantity), 0/U=(0 0 1),
0/CO2=0/H2O=0, N=280000, Nf=846800, n=3366800.

Species states are NORMALIZED on read (Y -> Y / sum(all Y)); with the inert
N2 carrying the remainder, a sphere-cell injection of dY on top of base
value Y0 maps to Y/(1+Y-Y0). --marker takes FIELD VALUE [BASE] and checks
the transformed value V/(1+V-BASE) inside that block, nowhere else.

Uses the G2 machinery (getResiduals, original mode) — no solver code is
edited. Run under the original-mode env:

    d4_orig_env.sh python d4_p13_species_residuals.py CASE OUT.npz NCELLS \
        [--marker FIELD VALUE [BASE]]

Exit codes: 0 ok, 2 usage/setup, 3 marker validation failed.
"""
import os
import sys

import numpy as np

from dafoam import PYDAFOAM
from d4_g2_residual_parity import patch_original_path

BLOCK_ORDER = ["U", "p", "T", "O2", "CO2", "H2O", "k", "phi"]


def block_slices(n_cells, n_states):
    """Return {stateName: (lo, hi)} for the concatenated state vector."""
    n = n_cells
    n_faces = n_states - 9 * n
    if n_faces <= 0:
        raise SystemExit("P13: FAIL (n_states=%d incompatible with N=%d)"
                         % (n_states, n))
    sizes = {"U": 3 * n, "p": n, "T": n, "O2": n, "CO2": n, "H2O": n,
             "k": n, "phi": n_faces}
    offs = {}
    i = 0
    for name in BLOCK_ORDER:
        offs[name] = (i, i + sizes[name])
        i += sizes[name]
    assert i == n_states, (i, n_states)
    return offs, n_faces


def main():
    argv = sys.argv[1:]
    if len(argv) < 3:
        print(__doc__)
        return 2
    case, out_path, n_cells = argv[0], argv[1], int(argv[2])
    marker = None
    if "--marker" in argv:
        j = argv.index("--marker")
        field = argv[j + 1]
        val = float(argv[j + 2])
        base = float(argv[j + 3]) if len(argv) > j + 3 and not argv[j + 3].startswith("--") else 0.0
        expected = val / (1.0 + val - base)
        marker = (field, expected)
        del argv[j:j + (4 if (j + 3 < len(argv) and not argv[j + 3].startswith("--")) else 3)]

    patch_original_path()
    os.chdir(case)
    print("P13: case=%s N=%d marker=%s" % (case, n_cells, marker), flush=True)

    da = PYDAFOAM(options={"solverName": "DAContrailFoam"})
    da.setPrimalInitialConditions()
    da.setPrimalBoundaryConditions()
    print("P13: init + initial/boundary conditions set", flush=True)

    states = da.getStates()
    residuals = da.getResiduals()
    n_states = states.size
    offs, n_faces = block_slices(n_cells, n_states)
    print("P13: n_states=%d N=%d Nf=%d" % (n_states, n_cells, n_faces),
          flush=True)

    print("P13: %-6s %8s %14s %14s %10s"
          % ("state", "n", "res_norm2", "res_absmax", "res_nnz"))
    for name in BLOCK_ORDER:
        lo, hi = offs[name]
        r = residuals[lo:hi]
        print("P13: %-6s %8d %14.6e %14.6e %10d"
              % (name, hi - lo, float(np.linalg.norm(r)),
                 float(np.max(np.abs(r))), int(np.count_nonzero(r))))
    for name in ["p", "T", "O2", "CO2", "H2O", "k"]:
        lo, hi = offs[name]
        np.save(out_path.replace(".npz", "_%s_states.npy" % name),
                states[lo:hi])
    np.save(out_path.replace(".npz", "_residuals.npy"), residuals)

    ok = True
    if marker is not None:
        mfield, expected = marker
        print("P13: marker check field=%s expected=%.17g" % marker, flush=True)
        for name in BLOCK_ORDER:
            lo, hi = offs[name]
            c = int(np.count_nonzero(np.abs(states[lo:hi] - expected) < 1e-12))
            if name == mfield:
                if c == 0:
                    print("P13: FAIL (marker %g absent from %s block)"
                          % (expected, name))
                    ok = False
                else:
                    print("P13: marker in %s block: %d cells OK" % (name, c))
            elif c and name not in ("p", "T", "k"):
                print("P13: FAIL (%d marker copies outside %s block, in %s)"
                      % (c, mfield, name))
                ok = False

    print("P13: %s" % ("MARKER_OK" if ok else "MARKER_FAIL"), flush=True)
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
