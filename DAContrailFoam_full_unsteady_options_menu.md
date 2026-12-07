# DAContrailFoam — full-unsteady options menu (all ways to get a gradient of the unsteady objective)

**Provenance.** Reconstructed 2026-10-21 by OpenCODE from the summary in
`RestartOpenCOde_MiMo_session_21Oct2026.md` §4c ("delivered IN CHAT ONLY
2026-10-20"). Original chat text unrecoverable; structure follows the summary,
numbers are today's measurements. Status: proposed menu — nothing here is
approved work until the user picks it. Companion docs:
`DAContrailFoam_adjoint_decision_protocol.md` (the selected path),
`dacontrailfoam_shadowing_prompt_sequence.md` (shadowing detail),
`DAContrailFoam_frozen_closure_mean_design.md` (non-unsteady fallback).

## Cost anchors used below (measured on `probe_stageA`, 5593 cells / 67683 states)

| item | measured |
|---|---|
| forward primal, 15 steps (ADR) | **3.3 s** (`s1_base.log`, `s1_rev_h7.log`) |
| one reverse step (assemble `(dR/dW)^T` + GMRES + 3 VJPs) | **~1300 s**, peak RSS ~5.7 GB |
| one FD pair (±h primal + env startup) | ~40 s per h, 9-run sweep = 4 min |
| reverse window that stays clean | **~6–7 steps** (T5: sign flip + ×164 at n=8) |
| control dimension | **1** (`alphaJet`, scalar `patchVar`) |
| cgroup | 7 GB, no swap, ≤2 jobs ⇒ **one reverse job at a time** |

Two structural facts drive this menu: (i) the control is a *scalar*, so the
"one adjoint solves all controls" advantage of AD does not apply here; (ii)
the reverse recursion amplifies beyond ~7 steps while the forward map is
cheap and deterministic.

## Option 1 — Shadowing family (NILSS / NILSAS / least-squares shadowing)

Aims at `lim_{T→∞} (1/T) dJ/dα` directly by correcting the dual with
quasi-shadowing directions, so the time average is unbiased without a
well-behaved single dual.
- **Cost:** m restarts + segment QR + offline linear algebra; segments ≤ the
  clean horizon (~6 steps ⇒ many segments).
- **Prerequisites:** primal determinism, segmentation audit, tangent
  prototype (Prompts 0–11 of the shadowing sequence, all still unwritten).
- **Fit to evidence:** matches the documented failure mode (amplifying dual),
  but is the heaviest engineering item here.
- **Trigger:** protocol Step 6 branch A, or earlier only by explicit user
  decision. Guardrail: "M ≈ 0 kill criterion" — if the corrector space stays
  empty, stop and do not escalate.

## Option 2 — Windowed / tapered (filtered-horizon) adjoints

Keep the conventional reverse recursion but restrict the objective to a
window of H steps with per-step weights `c_n` (uniform / Hann / half-cosine),
and truncate (or taper) the dual below the window start.
- **Cost:** H reverse steps ≈ H × 1300 s (H=5: 2.3 h, H=7: 3.0 h, one job).
- **Fit to evidence:** this is exactly what protocol Steps 1–5 evaluate
  against an FD anchor; Step 1 result (2026-10-21) is in the runbook.
- **Trigger:** *in progress* — the currently selected path.

## Option 3 — Forward tangent with QR reorthonormalisation (m = 1)

Propagate `dW/dα` forward alongside the primal, reorthonormalise every step
(m=1 ⇒ one vector, renormalise + record the growth factor).
- **Cost:** ≈ forward primal + 1 tangent solve/step (no `(dR/dW)^T`); memory
  +1 state vector; reorthonormalisation is O(n).
- **Why it is attractive here:** the failure is *dual* amplification; a
  forward tangent with periodic renormalisation survives chaotic growth and
  yields, per step, both `dJ_n/dα` and the local growth factor (a direct
  measurement of the amplification the reverse sweep trips over).
- **Fit to evidence:** the objective is a *finite-horizon* sum, so the
  tangent gives the full-path derivative (including the upstream terms the
  truncated dual drops) — the natural cross-check of Step-1's FD.
- **Prerequisites:** forward-mode ADF is **dead** in this build (G5 record:
  diverges ~step 65, `dJ/dα = 4.989e+30`) ⇒ needs a hand-written tangent or
  a checked ADF revival; that is new C++/Python work, not a flag.

## Option 4 — Deterministic FD (windowed and full-path)

Finite differences of the *same discrete primal* the AD linearises, with
fixed seeds/dt and an h-sweep under the 25% rule.
- **Cost:** 2 primals per direction per h ⇒ a 9-run sweep is ~4 minutes; even
  a full 960-step matrix is minutes, not hours.
- **Fit to evidence:** already the protocol's *anchor* (Step 1) and the G5
  FD side (PASS). Deterministic (R1/R2 bitwise repeatable), no dual, no tape.
- **Limits:** cost scales with control dimension (fatal if `alphaJet` is
  ever replaced by a per-cell field); round-off vs truncation must stay
  inside the 25% rule; it is a derivative *of the discrete system*, which is
  what we want, but it does not validate the AD machinery (that is AD's own
  gate, G5).

## Option 5 — Space-time Krylov (block / multiple-RHS over the window)

Solve the window's coupled linear systems with a block Krylov basis spanning
time (all steps at once) instead of marching a single dual backwards.
- **Cost:** k RHS vectors resident for the window; assembly of the
  window-block operator; implementation is a new driver (the current route B
  is per-step).
- **Fit to evidence:** removes the *sequential* recursion (the amplification
  path) at the price of conditioning of the block system — unmeasured here.
- **Trigger:** only after Steps 2–5 fail to produce a plateau; requires a new
  pre-registered study, not an edit of `d4_g5_adr_reverse.py`.

## Option 6 — Filtered duals

Solve the adjoint for a low-pass–filtered objective (time or frequency
filter on `f_n` and on the dual), suppressing the high-frequency content that
amplifies.
- **Cost:** same reverse sweep with filtered seeds/weights — needs a *new*
  study driver (the driver's `dFScaling` is uniform-only).
- **Fit to evidence:** indistinguishable in cost from Option 2 for uniform
  windows; overlaps protocol Step 2 (taper study) — do not run both as
  separate programmes.

## Option 7 — Hybrid: short-window AD + FD anchor (and frozen-closure branch)

Use the cheap, verified FD for the scalar control; use the short-window AD
only where AD is *required* (to validate machinery, or for high-dimensional
controls later); keep the frozen-closure stationary branch (M0–M3) as the
independent path for a mean objective.
- **Cost:** near zero incremental (Step-1 assets already exist; M0 is a
  standalone extractor).
- **Fit to evidence:** matches the economics in the table above and does not
  require solving dual amplification at all.
- **Trigger:** available *now* as a decision outcome of Step 5/6.

## Decision discipline

Whichever option is picked, the pre-registration rules of
`DAContrailFoam_adjoint_decision_protocol.md` apply: gates fixed before the
number is seen, `d4_g5_adr_reverse.py` untouched, study scripts are new
files, ≤2 jobs, SHA1Digest deleted before every AD run, status words
implemented / built / locally validated / proposed / study only.
