#!/usr/bin/env python3
"""Phase D4 case builder: jet-velocity-scale input alpha (audit section 5).

Creates a fresh case from a base case (default /tmp/stage3/d4_g3, which
already holds the complete 0/ state set including 0/phi) with:

  * 0/alphaJet  dimensionless carrier field for the jet velocity scale
                (internalField 1.0, inlet fixedValue, outlet/wall
                zeroGradient).  It is registered in the mesh database by
                the inlet coded BC in 0/U itself, lazily, on its first
                evaluation (create-if-missing MUST_READ block) -- a
                readFields function object cannot be used because
                functionObjectList::start() only fires inside the first
                runTime.run()/loop() call, i.e. after that first
                evaluation.
  * 0/U         inlet coded BC: creates alphaJet if absent, then reads it:
                jetVal = 96.4 * alphaJet (identical to the previous
                literal 96.4 at alpha = 1).
  * controlDict endTime / writeControl / writeInterval, and optionally the
                G4b non-smooth instrumentation coded FO (audit section 7).

Only 0/, constant/ and system/ are copied: no time directories, no
dynamicCode (the BC/FO recompile themselves under the active WM_AD_MODE).

Usage:
    python d4_alpha_setup.py --base /tmp/stage3/d4_g3 \
        --out /tmp/stage3/d4_g5_j0a --endTime 0.012 --writeInterval 0.012
    python d4_alpha_setup.py ... --g4b --g4b-enable     # G4b case
"""
import argparse
import os
import shutil
import sys

PATCH_NAMES = ("inlet", "outlet", "cylinderWall")

# Lazy registration of the alphaJet carrier field: the inlet coded BC runs
# this block at its first evaluation (during setPrimalInitialConditions,
# well before set_solver_input and solvePrimal), reads 0/alphaJet from disk
# and registers it in the mesh database.  The function-object route cannot
# be used: functionObjectList::start() only fires inside the first
# runTime.run()/DASolver::loop() call, i.e. after the inlet BC has already
# evaluated.  MUST_READ (not NO_READ) so the patch types from 0/alphaJet
# (inlet fixedValue, required by DAInputPatchVar) are honoured.
ALPHA_CREATE = """            if (!db().foundObject<volScalarField>("alphaJet"))
            {
                volScalarField* alphaJetPtr = new volScalarField
                (
                    IOobject
                    (
                        "alphaJet",
                        "0",
                        db(),
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE,
                        true
                    ),
                    refCast<const fvMesh>(db())
                );
                if (!db().foundObject<volScalarField>("alphaJet"))
                {
                    alphaJetPtr->checkIn();
                }
            }
"""

ALPHA_LOOKUP = """            const volScalarField& alphaJet =
                db().lookupObject<volScalarField>("alphaJet");
            const scalar jetScale =
                alphaJet.boundaryField()[patch().index()][0];
            const scalar jetVal = 96.4 * jetScale;"""

ALPHA_JET_FILE = """\
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2512                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      alphaJet;
}

// Jet velocity scale: inlet Uz = 96.4 * alphaJet (alphaJet = 1 is the
// reference case).  Registered in the mesh database by the inlet coded
// fixedValue BC in 0/U on its first evaluation (lazy create-if-missing),
// written by DAFoam's patchVar input (set_solver_input), read by that
// inlet BC every updateCoeffs.

dimensions      [0 0 0 0 0 0 0];

internalField   uniform 1.0;

boundaryField
{
    inlet
    {
        type            fixedValue;
        value           uniform 1.0;
    }

    outlet
    {
        type            zeroGradient;
    }

    cylinderWall
    {
        type            zeroGradient;
    }
}

// ************************************************************************* //
"""

# G4b instrumentation (audit section 7).  `enabled` is flipped by --g4b-enable;
# disabled it is never executed, so the coded FO never compiles in the G4a/G5
# runs.  It only reads fields and prints -- it never writes or modifies them.
G4B_FO = """\
    g4bNonsmooth
    {
        type            coded;
        libs            ("libutilityFunctionObjects.so");
        name            g4bNonsmooth;
        enabled         @ENABLED@;
        log             true;
        executeControl  timeStep;
        executeInterval 1;
        writeControl    writeTime;

        codeInclude
        #{
            #include "fvcSurfaceIntegrate.H"
            #include "surfaceInterpolate.H"
        #};

        codeExecute
        #{
            const fvMesh& mesh = refCast<const fvMesh>(obr_);

            Info << "G4B time " << mesh.time().value()
                 << " index " << mesh.time().timeIndex() << nl;

            // section 7 items 4 and 6: KK = 0.5*(filter(magSqr U) -
            // magSqr(filter U)) exactly as DADynamicKEqn computes it
            // (LES filter "simple" = simpleFilter: area-weighted linear
            // interpolation).  Reported pre-clamp, i.e. the value the
            // max(KK,0)/clamp_min(SMALL) operations actually see.
            if (mesh.foundObject<volVectorField>("U"))
            {
                const volVectorField& U =
                    mesh.lookupObject<volVectorField>("U");
                const surfaceScalarField magSf(mesh.magSf());
                const volScalarField invArea(
                    1.0/fvc::surfaceSum(magSf));
                const volVectorField fU(
                    fvc::surfaceSum(magSf*fvc::interpolate(U))*invArea);
                const volScalarField fMagSqrU(
                    fvc::surfaceSum(
                        magSf*fvc::interpolate(magSqr(U)))*invArea);
                const volScalarField KK(
                    0.5*(fMagSqrU - magSqr(fU)));

                scalar kkMin = gMin(KK.primitiveField());
                label nNeg = 0;
                label nLtSmall = 0;
                forAll(KK, cellI)
                {
                    if (KK[cellI] < 0.0) nNeg++;
                    if (KK[cellI] < SMALL) nLtSmall++;
                }
                Info << "G4B KKmin " << kkMin
                     << " nNeg " << nNeg
                     << " nLtSMALL " << nLtSmall
                     << " nCells " << KK.size() << nl;
            }

            // section 7 items 1 and 2: Y.clamp_min(0) in YEqnContrail.H
            // and DAResidualContrailFoam.C.  A post-clamp field can only be
            // exactly 0 (never negative), so min == 0 flags the clamp as
            // active somewhere in this window.
            const char* names[4] = {"O2", "CO2", "H2O", "N2"};
            for (label i = 0; i < 4; i++)
            {
                const word sName(names[i]);
                if (!mesh.foundObject<volScalarField>(sName)) continue;
                const volScalarField& Yf =
                    mesh.lookupObject<volScalarField>(sName);
                scalar yMin = gMin(Yf.primitiveField());
                label nNonPos = 0;
                forAll(Yf, cellI)
                {
                    if (Yf[cellI] <= 0.0) nNonPos++;
                }
                Info << "G4B species " << sName << " min " << yMin
                     << " nNonPos " << nNonPos << nl;
            }

            // section 7 items 6 and 7: k floor (sqrt(k_) smoothness)
            if (mesh.foundObject<volScalarField>("k"))
            {
                const volScalarField& kf =
                    mesh.lookupObject<volScalarField>("k");
                Info << "G4B kmin " << gMin(kf.primitiveField()) << nl;
            }

            return true;
        #};
    }

"""


def read_text(path):
    with open(path, "r") as fh:
        return fh.read()


def write_text(path, text):
    with open(path, "w") as fh:
        fh.write(text)


def patch_control_dict(path, end_time, write_interval, g4b, g4b_enable,
                       write_control="adjustableRunTime"):
    text = read_text(path)

    def set_entry(text, key, value):
        import re

        pat = re.compile(r"(?m)^%s\s+[^;]*;" % key)
        if not pat.search(text):
            raise SystemExit("FATAL: no '^%s ...;' entry in %s" % (key, path))
        return pat.sub("%s %s;" % (key, value), text, count=1)

    text = set_entry(text, "endTime", "%.10g" % end_time)
    text = set_entry(text, "writeControl", write_control)
    text = set_entry(text, "writeInterval", "%.10g" % write_interval)

    marker = "functions\n{\n"
    if marker not in text:
        raise SystemExit("FATAL: no 'functions\\n{\\n' block in %s" % path)
    insert = ""
    if g4b:
        insert += G4B_FO.replace(
            "@ENABLED@", "true" if g4b_enable else "false")
    if insert:
        text = text.replace(marker, marker + insert, 1)

    write_text(path, text)


def patch_fv_schemes(path):
    """DAResidualContrailFoam looks up div(pc) for isPC residual evaluations
    (DAFoam convention: bounded Gauss upwind); add it if the case lacks it."""
    text = read_text(path)
    if "div(pc)" in text:
        return
    marker = "divSchemes\n{\n"
    if marker not in text:
        raise SystemExit("FATAL: no 'divSchemes\\n{\\n' block in %s" % path)
    text = text.replace(
        marker,
        marker + "    div(pc)                                             "
                 "bounded Gauss upwind;\n\n",
        1)
    write_text(path, text)


def patch_zero_u(path):
    text = read_text(path)

    old = "const scalar jetVal = 96.4;"
    if old not in text:
        raise SystemExit("FATAL: '%s' not found in %s" % (old, path))
    text = text.replace(old, ALPHA_CREATE + ALPHA_LOOKUP, 1)

    inc = "#include <cmath>"
    if inc in text:
        text = text.replace(inc, inc + '\n            #include "volFields.H"', 1)
    else:
        raise SystemExit("FATAL: codeInclude marker not found in %s" % path)

    write_text(path, text)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--endTime", type=float, required=True)
    parser.add_argument("--writeInterval", type=float, default=None,
                        help="controlDict writeInterval (default = endTime, "
                             "i.e. only the final write)")
    parser.add_argument("--writeControl", default="adjustableRunTime",
                        choices=["adjustableRunTime", "timeStep"],
                        help="controlDict writeControl; use timeStep+interval 1 "
                             "for ADR reverse runs (per-step checkpoints)")
    parser.add_argument("--g4b", action="store_true",
                        help="add the G4b instrumentation coded FO")
    parser.add_argument("--g4b-enable", action="store_true",
                        help="add the G4b FO with enabled true")
    args = parser.parse_args()

    write_interval = args.endTime if args.writeInterval is None else args.writeInterval

    for sub in ("0", "constant", "system"):
        src = os.path.join(args.base, sub)
        if not os.path.isdir(src):
            raise SystemExit("FATAL: missing %s" % src)

    # the base must be complete: 0/ holds every adjoint state incl. phi
    missing = [f for f in ("p", "T", "O2", "CO2", "H2O", "U", "phi", "k")
               if not os.path.exists(os.path.join(args.base, "0", f))]
    if missing:
        raise SystemExit("FATAL: base 0/ misses state fields: %s" % missing)

    if os.path.exists(args.out):
        shutil.rmtree(args.out)
    os.makedirs(args.out)
    for sub in ("0", "constant", "system"):
        shutil.copytree(os.path.join(args.base, sub),
                        os.path.join(args.out, sub))

    zero_u = os.path.join(args.out, "0", "U")
    patch_zero_u(zero_u)
    patch_fv_schemes(os.path.join(args.out, "system", "fvSchemes"))
    write_text(os.path.join(args.out, "0", "alphaJet"), ALPHA_JET_FILE)
    patch_control_dict(os.path.join(args.out, "system", "controlDict"),
                       args.endTime, write_interval, args.g4b,
                       args.g4b_enable, args.writeControl)

    # verification
    cd = read_text(os.path.join(args.out, "system", "controlDict"))
    u = read_text(zero_u)
    checks = {
        "0/alphaJet written": os.path.exists(
            os.path.join(args.out, "0", "alphaJet")),
        "0/phi present": os.path.exists(os.path.join(args.out, "0", "phi")),
        "alphaJet lazy-create in 0/U":
            "foundObject<volScalarField>(\"alphaJet\")" in u,
        "endTime set": ("endTime %s;" % fmt(args.endTime)) in cd.replace("\t", " "),
        "jetVal reads alphaJet": "lookupObject<volScalarField>(\"alphaJet\")" in u,
        "volFields.H included": "volFields.H" in u,
        "div(pc) in fvSchemes": "div(pc)" in read_text(
            os.path.join(args.out, "system", "fvSchemes")),
        "g4b FO enabled": ("g4bNonsmooth" in cd and "enabled         true" in cd),
    }
    if not args.g4b:
        checks.pop("g4b FO enabled")
        checks["g4b absent or disabled"] = (
            "g4bNonsmooth" not in cd or "enabled         false" in cd)

    print("SETUP: out=%s endTime=%.10g writeControl=%s writeInterval=%.10g "
          "g4b=%s"
          % (args.out, args.endTime, args.writeControl, write_interval,
             "enabled" if (args.g4b and args.g4b_enable) else
             ("added-disabled" if args.g4b else "no")))
    ok = True
    for name, good in checks.items():
        print("SETUP: [%s] %s" % ("OK" if good else "FAIL", name))
        ok = ok and good
    print("SETUP: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def fmt(value):
    return "%.10g" % value


if __name__ == "__main__":
    sys.exit(main())
