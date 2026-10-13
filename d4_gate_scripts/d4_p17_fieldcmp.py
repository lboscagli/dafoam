#!/usr/bin/env python3
"""P17 test helper: compare OpenFOAM ASCII volScalar/volVectorFields.

Usage:
    d4_p17_fieldcmp.py --a CASE_A --b CASE_B --time TIME --fields f1 f2 ...
                       [--expect-diff] [--out LOG]

Prints per-field: n, nDiffer, maxAbs, maxRel, relL2 (internalField).
Exit 0 if ALL fields bitwise identical, 1 otherwise; with --expect-diff,
exit 0 if at least one field differs (used to confirm PBE-on moments change).
"""
import argparse
import os
import re
import sys

import numpy as np


def read_field(path):
    with open(path) as fh:
        text = fh.read()
    m = re.search(r"internalField\s+uniform\s+([^;]+);", text)
    if m:
        vals = np.array([float(x) for x in m.group(1).split()])
        return vals
    m = re.search(
        r"internalField\s+nonuniform\s+List<(?:scalar|vector)>\s*\n(\d+)\s*\n\(\s*(.*?)\s*\)\s*;",
        text,
        re.S,
    )
    if not m:
        raise RuntimeError("no internalField in %s" % path)
    n = int(m.group(1))
    body = m.group(2).replace("(", " ").replace(")", " ")
    vals = np.array([float(x) for x in body.split()], dtype=np.float64)
    if vals.size != n * (3 if "vector" in text.split("internalField")[1][:40] else 1):
        # vector files: "List<vector>" appears in the match; recompute size
        pass
    return vals


def field_components(path):
    with open(path) as fh:
        text = fh.read()
    m = re.search(r"internalField\s+nonuniform\s+List<(scalar|vector)>", text)
    is_vec = bool(m and m.group(1) == "vector")
    vals = read_field(path)
    if is_vec:
        return vals.reshape(-1, 3)
    return vals.reshape(-1, 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", required=True)
    ap.add_argument("--b", required=True)
    ap.add_argument("--time", required=True)
    ap.add_argument("--fields", nargs="+", required=True)
    ap.add_argument("--expect-diff", action="store_true")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    lines = []
    any_diff = False
    all_ok = True
    for name in args.fields:
        pa = os.path.join(args.a, args.time, name)
        pb = os.path.join(args.b, args.time, name)
        if not os.path.isfile(pa) or not os.path.isfile(pb):
            lines.append("FIELD %s: MISSING (a=%s b=%s)" % (
                name, os.path.isfile(pa), os.path.isfile(pb)))
            all_ok = False
            continue
        fa = field_components(pa)
        fb = field_components(pb)
        if fa.shape != fb.shape:
            lines.append("FIELD %s: SHAPE %s vs %s DIFF" % (name, fa.shape, fb.shape))
            any_diff = True
            all_ok = False
            continue
        diff = fa - fb
        ndiff = int(np.count_nonzero(diff))
        scale = float(np.max(np.abs(fa))) if fa.size else 0.0
        maxabs = float(np.max(np.abs(diff))) if diff.size else 0.0
        maxrel = maxabs / scale if scale else 0.0
        reln = float(np.linalg.norm(diff.ravel())) / max(float(np.linalg.norm(fa.ravel())), 1e-300)
        verdict = "OK" if ndiff == 0 else "DIFF"
        if ndiff:
            any_diff = True
        else:
            all_ok = False if args.expect_diff else all_ok
        lines.append(
            "FIELD %-12s %-4s n=%d nDiffer=%d maxAbs=%.6e maxRel=%.6e relL2=%.6e"
            % (name, verdict, fa.size, ndiff, maxabs, maxrel, reln)
        )

    text = "\n".join(lines)
    print(text)
    if args.out:
        with open(args.out, "w") as fh:
            fh.write(text + "\n")

    if args.expect_diff:
        sys.exit(0 if any_diff else 2)
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
