#!/usr/bin/env python
"""Phase D4 G5 acceptance analysis (audit section 9, D3 gates R1-R4).

Reads the D4 G5 run logs from a log dir (default /workspace/logs):

  baseline pair   j0a, j0b            (R1 determinism, h=0)
  FD pairs        p005/m005, p01/m01, p02/m02   (h = 0.005, 0.01, 0.02)
  AD run          g4_adf              (forward-mode dJ/dalpha)

and reports:

  R1 bit-identical baseline repeat          (max abs diff == 0)
  R2 identical Time= series across all runs
  R3 offline window mean vs evalFunctions   (<=1e-9 rel)
  R4 sample count == T_win/dt exactly
  G7 primal health (primalFail=0, no NaN, clean exits)
  sampling noise sigma_inst / tau_int / sigma_J from the baseline window
  D3 SNR rule:  |J+ - J-| >= 5*sqrt(2)*sigma_J   per h
  FD central differences + curvature + 95% CI
  acceptance: |AD - FD|/|FD| <= 1e-4  (audit G5)
  step-size consistency of the two largest h (D3 G6, 25%, same sign)

Exit 0 iff R1-R4 + G7 pass and at least one h passes acceptance with
SNR satisfied.  Everything is printed either way.

Usage: python d4_g5_analysis.py [--logdir /workspace/logs]
"""

import argparse
import re

import numpy as np

BASE, REPEAT = "j0a", "j0b"
PAIRS = {0.005: ("p005", "m005"), 0.01: ("p01", "m01"), 0.02: ("p02", "m02")}
DOUBLE_RUNS = [BASE, REPEAT] + [c for pair in PAIRS.values() for c in pair]
ADF_LOG = "g4_adf"
T0, T1 = 0.0, 0.012
TOL_R3 = 1e-9
TOL_G5 = 1e-4
TOL_G5_2 = 1e-3          # D-c secondary (clip-relaxed, resource/noise-qualified)
TOL_G6 = 0.25
Z95 = 1.96


def parse_log(path):
    out = {"path": path}
    with open(path) as fh:
        txt = fh.read()
    m = re.search(r"primalFail=(\d+)", txt)
    out["primalFail"] = int(m.group(1)) if m else -1
    m = re.search(r"RUN: J=([0-9.eE+-]+)", txt)
    out["J"] = float(m.group(1)) if m else np.nan
    m = re.search(r"RUN: dJ/dalpha=([0-9.eE+-]+)", txt)
    out["dJ_ad"] = float(m.group(1)) if m else np.nan
    out["done"] = "RUN: DONE" in txt
    out["exit"] = int(m.group(1)) if (m := re.search(r"^EXIT=(-?\d+)", txt, re.M)) else None
    out["times"] = np.array(
        [float(x) for x in re.findall(r"^Time = ([0-9.eE+-]+)", txt, re.M)])
    out["series"] = np.array(
        [float(x) for x in
         re.findall(r"^meanTOutlet: ([0-9.eE+-]+) average:", txt, re.M)])
    return out


def tau_int(x):
    """Integral time scale in samples: sum of ACF to first non-positive lag."""
    xc = x - x.mean()
    n = len(xc)
    acf = np.correlate(xc, xc, mode="full")[n - 1:] / np.dot(xc, xc)
    lag = 1
    while lag < len(acf) and acf[lag] > 0.0:
        lag += 1
    return float(np.sum(acf[:lag]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--logdir", default="/workspace/logs")
    ap.add_argument("--ad-rev", default=None,
                    help="reverse-mode log supplying dJ_ad via "
                         "'REV: dJ/dalpha=' (complete runs only); "
                         "g4_adf.log stays loaded for G7/R bookkeeping")
    ap.add_argument("--t1", type=float, default=T1,
                    help="window end for the R4 check (default 0.012; "
                         "pass 0.00125 for the D-b coarse window)")
    args = ap.parse_args()

    logs = {name: parse_log("%s/g5_%s.log" % (args.logdir, name))
            for name in DOUBLE_RUNS}
    logs[ADF_LOG] = parse_log("%s/%s.log" % (args.logdir, ADF_LOG))
    base, rep = logs[BASE], logs[REPEAT]
    ad = logs[ADF_LOG]
    if args.ad_rev:
        with open(args.ad_rev) as fh:
            m_rev = re.search(r"REV: dJ/dalpha=([0-9.eE+-]+)", fh.read())
        if not m_rev:
            raise SystemExit("FATAL: no gated 'REV: dJ/dalpha=' in %s"
                             % args.ad_rev)
        dJ_ad, ad_path = float(m_rev.group(1)), args.ad_rev
    else:
        dJ_ad, ad_path = ad["dJ_ad"], ad["path"]
    t1 = args.t1

    dt = float(np.mean(np.diff(base["times"])))
    n_expect = int(round((t1 - T0) / dt))
    results = []

    # --- G7 primal health -------------------------------------------------
    bad = [n for n, lg in logs.items()
           if lg["primalFail"] != 0 or not lg["done"] or lg["exit"] not in (0, None)
           or not np.all(np.isfinite(lg["series"]))]
    results.append(("G7 primal health (primalFail=0, DONE, finite series)",
                    not bad, "bad: %s" % (bad or "none")))

    # --- R1 determinism ---------------------------------------------------
    same_series = (base["series"].shape == rep["series"].shape
                   and float(np.max(np.abs(base["series"] - rep["series"]))) == 0.0)
    same_J = base["J"] == rep["J"]
    results.append(("R1 determinism (j0a/j0b bit-identical series and J)",
                    same_series and same_J,
                    "max|diff|=%g  J equal=%s" % (
                        float(np.max(np.abs(base["series"] - rep["series"])))
                        if base["series"].shape == rep["series"].shape else "shape",
                        same_J)))

    # --- R2 dt sequence ---------------------------------------------------
    ref_t = base["times"]
    r2_bad = [n for n, lg in logs.items()
              if lg["times"].shape != ref_t.shape or not np.array_equal(lg["times"], ref_t)]
    results.append(("R2 identical Time= series across all %d runs" % len(logs),
                    not r2_bad, "bad: %s" % (r2_bad or "none")))

    # --- R3 objective plumbing -------------------------------------------
    r3 = abs(base["series"].mean() - base["J"]) / abs(base["J"])
    results.append(("R3 offline mean vs evalFunctions <= 1e-9 rel",
                    r3 <= TOL_R3, "rel=%.3e" % r3))

    # --- R4 window membership --------------------------------------------
    r4_ok = (len(base["series"]) == n_expect and len(base["times"]) == n_expect
             and abs(ref_t[0] - (T0 + dt)) < 1e-15
             and abs(ref_t[-1] - t1) < 1e-15)
    results.append(("R4 sample count == T_win/dt (%d)" % n_expect,
                    r4_ok, "n=%d nTime=%d t0=%.6g tN=%.6g"
                    % (len(base["series"]), len(base["times"]),
                       ref_t[0], ref_t[-1])))

    # --- sampling noise ---------------------------------------------------
    s = base["series"]
    sig_inst = float(s.std(ddof=1))
    tau = tau_int(s)
    sig_J = sig_inst * np.sqrt(2.0 * tau / len(s))
    thr = 5.0 * np.sqrt(2.0) * sig_J
    print("\nsampling: sigma_inst=%.6e K  tau_int=%.1f samples (%.4e s)"
          % (sig_inst, tau, tau * dt))
    print("          sigma_J=%.6e K   SNR threshold 5*sqrt2*sigma_J=%.6e K"
          % (sig_J, thr))
    print("          N_eff=%.1f   CI95_halfwidth(h) = 1.96*sqrt2*sigma_J/(2h)\n"
          % (len(s) / (2.0 * tau)))

    # --- FD table ---------------------------------------------------------
    J0 = base["J"]
    rows, fd = [], {}
    for h in sorted(PAIRS):
        cp, cm = PAIRS[h]
        Jp, Jm = logs[cp]["J"], logs[cm]["J"]
        d = (Jp - Jm) / (2.0 * h)
        curv = (Jp + Jm - 2.0 * J0) / (h * h)
        dj = abs(Jp - Jm)
        snr_ok = dj >= thr
        rel = abs(dJ_ad - d) / abs(d) if d != 0 else np.inf
        acc_ok = rel <= TOL_G5
        acc2_ok = rel <= TOL_G5_2
        fd[h] = (d, rel, snr_ok, acc_ok, dj, curv, acc2_ok)
        rows.append(
            (h, Jp, Jm, dj, d, rel, curv, snr_ok, acc_ok, acc2_ok,
             Z95 * np.sqrt(2.0) * sig_J / (2.0 * h)))
    print("%-8s %-24s %-24s %-11s %-14s %-10s %-6s %-6s %-6s %-10s"
          % ("h", "J+", "J-", "|J+-J-|", "FD dJ/da", "relAD", "SNR",
             "acc1e-4", "acc2e-3", "CI95half"))
    for (h, Jp, Jm, dj, d, rel, curv, snr_ok, acc_ok, acc2_ok, ci) in rows:
        print("%-8g %-24.17g %-24.17g %-11.4e %-14.6e %-10.3e %-6s %-6s %-6s %-10.3e"
              % (h, Jp, Jm, dj, d, rel, "PASS" if snr_ok else "FAIL",
                 "PASS" if acc_ok else "FAIL",
                 "PASS" if acc2_ok else "FAIL", ci))
    print("\nAD dJ/dalpha = %.17e   (AD log: %s)"
          % (dJ_ad, ad_path))
    print("curvature C(h) = (J+ + J- - 2*J0)/h^2 for reference (above table)")

    # --- gates ------------------------------------------------------------
    any_pass = any(fd[h][3] and fd[h][2] for h in fd)
    results.append(("G5 acceptance |AD-FD|/|FD| <= 1e-4 with SNR PASS",
                    any_pass,
                    "passing h: %s" % ([h for h in fd if fd[h][3] and fd[h][2]]
                                       or "none (SNR/acc detail above)")))
    results.append(("G5 acceptance <=1e-4 (any h, SNR reported separately)",
                    any(fd[h][3] for h in fd),
                    "passing h: %s" % ([h for h in fd if fd[h][3]] or "none")))

    h2 = sorted(fd)[-2:]
    d2 = [fd[h][0] for h in h2]
    g6_ok = (np.sign(d2[0]) == np.sign(d2[1])
             and abs(d2[0] - d2[1]) / max(abs(d2[0]), abs(d2[1])) <= TOL_G6)
    results.append(("G6 step-size consistency of h=%g,%g within 25%% same sign"
                    % tuple(h2), g6_ok, "FD: %.6e %.6e" % tuple(d2)))

    snr_any = any(fd[h][2] for h in fd)
    results.append(("D3 SNR rule satisfied by at least one h",
                    snr_any, "threshold %.4e K" % thr))

    print("\n=== gates ===")
    allok = True
    for name, ok, detail in results:
        print("%-4s %s  (%s)" % ("PASS" if ok else "FAIL", name, detail))
        allok &= bool(ok)
    # D-c: both numbers always printed; the verdict names the rule.
    rel005 = fd[0.005][1]
    hard_ok = all(ok for name, ok, _ in results
                  if not name.startswith("G5 acceptance")
                  and not name.startswith("D3 SNR"))
    print("\n=== D-c acceptance (primary vs h=0.005) ===")
    print("primary   |AD-FD|/|FD| = %.6e  <= 1e-4 : %s"
          % (rel005, "PASS" if rel005 <= TOL_G5 else "FAIL"))
    print("secondary |AD-FD|/|FD| = %.6e  <= 1e-3 : %s "
          "(resource/noise-qualified)"
          % (rel005, "PASS" if rel005 <= TOL_G5_2 else "FAIL"))
    if not hard_ok:
        verdict = "G5 = FAIL (hard requirement: R1-R4/G7/step-size)"
    elif rel005 <= TOL_G5:
        verdict = "G5 = PASS (primary 1e-4)"
    elif rel005 <= TOL_G5_2:
        verdict = "G5 = PASS (secondary 1e-3, resource/noise-qualified)"
    else:
        verdict = ("G5 = FAIL (primary 1e-4, secondary 1e-3, "
                   "resource/noise-qualified)")
    print(verdict)
    print("\nG5 ANALYSIS: %s" % ("PASS" if allok else "FAIL"))
    return 0 if allok else 1


if __name__ == "__main__":
    raise SystemExit(main())
