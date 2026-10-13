#!/usr/bin/env python3
"""Synthesize the inert (N2) field at a restart time for reduceIO DA cases."""
import re
import sys

case_t = sys.argv[1]  # e.g. /tmp/stage3/p17_da_rst/0.0005
inert = sys.argv[2]   # e.g. N2
species = sys.argv[3:]  # e.g. O2 CO2 H2O


def read_internal(path):
    text = open(path).read()
    m = re.search(r"internalField\s+uniform\s+([^;]+);", text)
    if m:
        return None, float(m.group(1).strip()), "uniform"
    m = re.search(
        r"internalField\s+nonuniform\s+List<scalar>\s*\n\s*(\d+)\s*\n\s*\((.*?)\)\s*;",
        text,
        re.S,
    )
    vals = [float(x) for x in m.group(2).split()]
    return vals, None, "nonuniform"


fields = []
n = None
for sp in species:
    vals, const, kind = read_internal("%s/%s" % (case_t, sp))
    if kind == "uniform":
        if n is None:
            # defer: need cell count from a nonuniform field later
            fields.append(("uniform", const))
        else:
            fields.append(("uniform", const))
    else:
        n = len(vals)
        fields.append(("list", vals))

if n is None:
    raise SystemExit("all species uniform: provide at least one nonuniform field")

norm = []
for kind, val in fields:
    if kind == "uniform":
        norm.append([val] * n)
    else:
        assert len(val) == n
        norm.append(val)

n2 = [max(0.0, 1.0 - sum(f[i] for f in norm)) for i in range(n)]
body = "\n".join("%.16g" % v for v in n2)

# template: the 0/ inert file keeps header + boundaryField
zero_dir = case_t.rsplit("/", 1)[0] + "/0"
text = open("%s/%s" % (zero_dir, inert)).read()
new = re.sub(
    r"internalField\s+nonuniform\s+List<scalar>\s*\n\s*\d+\s*\n\s*\(.*?\)\s*;",
    "internalField   nonuniform\nList<scalar>\n%d\n(\n%s\n);" % (n, body),
    text,
    flags=re.S,
)
if "internalField" not in new:
    new = re.sub(
        r"boundaryField\s*\{",
        "internalField   nonuniform\nList<scalar>\n%d\n(\n%s\n);\n\nboundaryField\n{\n"
        % (n, body),
        new,
        count=1,
    )
open("%s/%s" % (case_t, inert), "w").write(new)
print("wrote %s/%s n=%d min=%.6e max=%.6e" % (case_t, inert, n, min(n2), max(n2)))
