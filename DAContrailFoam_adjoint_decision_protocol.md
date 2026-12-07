# Six-step adjoint-decision protocol (pre-registered path, selected 2026-10-20)

**Provenance.** Reconstructed 2026-10-21 by OpenCODE from
`RestartOpenCOde_MiMo_session_21Oct2026.md` §4d (chat-only original,
unrecoverable) with the Step-1 execution detail added from today's runs.
Selected by the user 2026-10-20 as the path forward after T5 (NOT PASS).
Status words: study / proposed. No ADR-support claim; G5/G6 pending;
nothing committed.

## Purpose

Decide — with a *pre-registered* acceptance rule, before any AD number is
read — whether a usable short-horizon adjoint gradient exists for the
unsteady objective, or whether the programme moves to NILSS/NILSAS
(Step 6 branch A) or the frozen-closure stationary mean branch (Step 6
branch B, `DAContrailFoam_frozen_closure_mean_design.md`).

Inputs already on file: H_clean ≈ 6–7 steps of usable conventional reverse
(T5), FD side of G5 PASS, and — since 2026-10-21 — the Step-1 FD anchor.

## The six steps (pre-registered 2026-10-20; order is binding)

**Step 1 — short fixed-horizon FD anchor.**
H = 5 and 7 first; h-sweep; FD truth per H. Per H accept: FD h-consistency
(25% rule) and `|AD − FD|/|FD| ≤ 1e-4` against one truncated reverse run
per H using the same per-step weighting. *Executed 2026-10-21 — runbook
"Session 2026-10-21"; execution record below.*

**Step 2 — tapered / windowed objective study** at fixed H = 7:
uniform / Hann / half-cosine per-step weights `c_n`.
Pass = all variants same sign, **CoV ≤ 5%** (coefficient of variation of
dJ/dα across the taper variants). *Executed 2026-10-21/22 — FAIL (CoV
47.9%), verdict below; runbook "Session 2026-10-21 (continued)".*

**Step 3 — Tikhonov / TSVD on the same horizon:**
Krylov-subspace TSVD `τ ∈ [1e-2 … 1e-8]` and/or lag-L recursion truncation.
Pass = stable across λ/τ decades with **< 5% spread**.
*Pre-registered 2026-10-22 before any Step-3 number existed — exact
operator / norm / truncation rule / run set / gate below.*

**Step 4 — horizon × regularization grid:**
`H ∈ {5, 7, 10, 15}` × `λ / τ / L`, every cell compared against the FD
truth for that H (FD from Step-1 machinery extended to H = 10, 15).

**Step 5 — plateau decision, PRE-REGISTERED.** A plateau exists only if
ALL hold:
1. sign consistency across taper × λ × two consecutive H values;
2. CoV ≤ 5%;
3. `|AD − FD| / |FD| ≤ 1e-4` — or D-c secondary `≤ 1e-3` *with*
   h-consistency — at two consecutive H;
4. FD 25% rule holds at those H;
5. bitwise repeat of the reported AD number.

D-c (runbook pre-registration, 2026-10-06) semantics are unchanged: primary
strict `≤1e-4` evaluated against the **h = 0.005 central difference**,
secondary `≤1e-3` always printed alongside and labelled
resource/noise-qualified; both printed; never a bare PASS.

**Step 6 — if no plateau:**
- **Branch A:** NILSS / NILSAS — segment QR, **M ≈ 0 kill criterion**,
  segments ≤ 6 steps (the measured clean horizon);
  see `dacontrailfoam_shadowing_prompt_sequence.md`.
- **Branch B:** frozen-closure mean adjoint branch — milestones M0–M3 of
  `DAContrailFoam_frozen_closure_mean_design.md`
  (M0 stats extractor is standalone and may run in parallel).

## Execution discipline (binding, unchanged)

- Study scripts are **new files only**; `d4_g5_adr_reverse.py`, gate
  scripts, OpenFOAM(-AD) sources, tolerances, objectives and physics are
  never modified.
- Never bare python: `D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python …`;
  delete `dynamicCode/*SHA1Digest*` before every AD run; ≤2 concurrent
  jobs (7 GB cgroup ⇒ one reverse job at a time).
- Cases are container-local `/tmp/stage3/`; base-case backup:
  `work/backup/probe_stageA_16Oct2026_preVerdict.tar.gz`.
- Status words: implemented / built / locally validated / proposed / study.
  Never "ADR support"; never "G5 passed".
- Do not commit unless explicitly asked.

## Step-1 execution record (2026-10-21)

Method (all artifacts under `work/logs/stageA/`, scripts
`work/scripts/d4_s1_{setup_window.py,run_fd.sh,analysis.py}` — NEW files):

- **Window construction:** `probe_stageA_h5` / `probe_stageA_h7` = copies of
  the base case with `startTime` moved to `t = (15 − H)·δt`, so each FD run
  advances exactly the last H steps of the base sweep from **frozen disk
  states** — the same map the truncated reverse differentiates (its ψ
  recursion starts with zero incoming adjoint at the window start).
- **Weighting identity (verified, not assumed):** the time-op window end
  index is the *absolute* final index while `iStart = 0`, so a window run's
  `getTimeOpFuncVal` already equals `(1/15)·Σ(window samples)` — identical
  to `getdFScaling = 0.0666667 = 1/15` used by every reverse step. Check:
  `J0 × 15 = 1040.0119070126871` vs `Σ X_window = 1040.0119070126873`.
- **FD leg:** 9-run h-sweep `h ∈ {0, ±0.0025, ±0.005, ±0.01, ±0.02}` per H,
  central differences, 25% rule on consecutive h.
- **AD leg:** `D4_G5_STEPS = H` on the base case, fresh `OUT` dir.
  H = 5 reuses T5 session-1 (user decision: it *is* the 5-step truncated
  sweep — fresh start at n=15, CHUNK stopped after n=11, REFRESH=1,
  bitwise n=15 term reproduced by today's H=7 run);
  H = 7 run today into `logs/stageA/s1_h7/`.
- **Base canonical run** (`s1_base.log`, `--reduceIO 0`) refreshed the
  restartable time dirs before the window copies were made; its
  `J = 208.001460138517615` matches the reverse driver's
  `J(ADR primal) = 208.00146013851761`.

**Step-1 result (2026-10-21, complete):**

| H | FD truth (h=0.005, uniform 1/15) | FD 25% rule | AD (truncated reverse, 1/15) | \|AD−FD\|/\|FD\| | 1e-4 | 1e-3 (D-c) |
|---|---|---|---|---|---|---|
| 5 | 1.3170437256349032e-04 | PASS | 2.3005338847546886e-04 (T5 s1, reused) | 7.467407e-01 | **FAIL** | **FAIL** |
| 7 | 2.9128943594969314e-04 | PASS | 1.0758752333293823e-02 (s1_h7, run today) | 3.593492e+01 | **FAIL** | **FAIL** |

→ **Step 1 = FD anchor established (both H); AD reference NOT
established (both H).** The H=7 term series shows the dual amplification
starting at n=10 (×21 jump), i.e. *inside* the nominally clean window, so
the bias is already present at H=5. Step 5's "two consecutive H" acceptance
cannot be met by the uniform window as-is → proceed to **Step 2 (taper
study at H=7)** and **Step 3 (Tikhonov/TSVD)**, with Step 6 (branch A/B) as
the pre-registered fallback. Full evidence, method and artifact table:
runbook "Session 2026-10-21".

## Step-2 pre-registration (2026-10-21 — written before any tapered number existed)

**Variants at H = 7** (weights in time order; `i = 0` at the window start /
truncation edge, `n = sweep_stop = 9`; `i = H−1` at the final step `n = 15`;
formulas confirmed by the user via the question tool on 2026-10-21):

- **uniform** — `c_i = 1` (Step-1 baseline, **reused, not re-run**:
  FD `2.9128943594969314e-04`, AD `1.0758752333293823e-02`).
- **Hann** — `c_i = 0.5·(1 − cos(2πi/(H−1)))`
  ⇒ `[0, 0.25, 0.75, 1, 0.75, 0.25, 0]`.
- **half-cosine (one-sided ramp)** — `c_i = 0.5·(1 − cos(πi/(H−1)))`
  ⇒ `[0, 0.0669872981, 0.25, 0.5, 0.75, 0.9330127019, 1]`.

Objective under variant c: `J_c = (1/15)·Σ_i c_i·f_{n(i)}` — same `1/15`
scale as Step 1, so `uniform` reproduces Step 1 exactly (bitwise for FD,
and for AD by IEEE `x·1.0 = x`).

**Gates (fixed by §4d before any tapered number):**
1. all three variants **same sign** (AD);
2. **CoV ≤ 5%** across the three variants, where
   `CoV = population std / |mean|` — evaluated on the **AD** values; the
   FD-side CoV is reported as a reference-quality control, and each
   variant's FD must itself pass the 25% h-rule to count as truth;
3. informational (not a Step-2 gate): per-variant `|AD−FD|/|FD|` at
   `h = 0.005` under D-c primary `1e-4` / secondary `1e-3`.

**Execution order / resources:** (1) tapered FD computed **offline from the
Step-1 ±h logs** — exact, because `J_c(±h)` is linear in the per-step
samples, so no new primal is needed; (2) two new reverse sweeps
(Hann, half-cosine), **sequential** (~2.6 h each, one at a time, 7 GB
cgroup), fresh `D4_G5_OUT` per variant, `REFRESH=1`, no CHUNK.
The taper driver is a NEW file; `d4_g5_adr_reverse.py` stays untouched and
is diff-audited against the new file (only taper additions allowed).

**Failure handling:** sign mismatch or `CoV > 5%` ⇒ **Step 2 FAIL**, go to
Step 3 (Tikhonov/TSVD at fixed H = 7); Step 2 is not re-run or redefined.

**Step-2 verdict (2026-10-22 — analysis saved, gates evaluated as
pre-registered):** FD side complete (all three variants positive, per-variant
25% rule PASS, FD control `CoV = 32.99%` recorded 2026-10-21 before any
tapered AD number existed). AD side complete after the halfcos relaunch
(the 2026-10-21 run was killed by the host power-off with no checkpoint;
relaunched from scratch 2026-10-22 with bitwise-identical first terms):
uniform `1.0758752333293823e-02` (rel `3.59e+01`), hann
`2.5195638549802106e-03` (rel `1.98e+01`), halfcos `1.0042496779974576e-02`
(rel `4.40e+01`); all three FAIL D-c `1e-4` and `1e-3` (informational).
**Gates: (1) same sign = PASS; (2) AD CoV = 4.793989e-01 > 5% = FAIL ⇒
Step 2 = FAIL → Step 3** (failure handler applied verbatim; Step 2 not
re-run or redefined). Evidence: `logs/stageA/s2_analysis_h7.txt`,
runbook "Session 2026-10-21 (continued)".

## Step-3 pre-registration (2026-10-22 — written after Step-2 FAIL, before any Step-3 number existed)

**Trigger:** the Step-2 failure handler (above, pre-registered 2026-10-21)
⇒ Step 3, Tikhonov/TSVD at fixed H = 7. **Method chosen:** Krylov-subspace
TSVD (the §4d primary option; implementable exactly as a new study
driver). Lag-L recursion truncation is **not** used and is not
pre-registered — adopting it later would require its own pre-registration
before any number exists.

**Scope / minimal run set (pinned):** uniform window `c ≡ 1`, H = 7, the
same 7-step truncated reverse sweep (n = 15 → 9), same case
`/tmp/stage3/probe_stageA`, `D4_G5_STEPS=7`, `D4_S2_TAPER=uniform`,
`REFRESH=1`, `CHUNK=0`, fresh `D4_G5_OUT` per run, **sequential** (one
reverse job at a time, SHA1Digest deleted before each). Grid pinned:
**τ ∈ {1e-2, 1e-4, 1e-6, 1e-8}** = 4 runs × ≈2.5 h ≈ 10 h. The untruncated
τ = 0 baseline is **not** re-run: its value is the existing Step-1 uniform
record `1.0758752333293823e-02`, reported alongside for context but not
part of the gate set. Each run writes
`<OUT>/g5_adr_reverse_partial.txt` plus pinned extras
`tau=…`, `method=tsvd_krylov`, `m=1000`.

**Exact operator (per step n):** `A_n = (dR/dW_n)^T` assembled by
`da.solverAD.calcdRdWT(0, mat)` at the same disk states as Steps 1–2
(identical states ⇒ bitwise-identical `A_n` across runs — the same
property by which H=7 reproduced T5 bitwise). Row-col scaling exactly as
route B: `rn, cn` = per-row / per-column **2-norms** (`√Σ a_ij²`),
`dr = unit_scale(rn)`, `dc = unit_scale(cn)` with `unit_scale` unchanged
(median-of-positives, clip ±1e12); scaled operator `op = Dr A Dc`.

**RHS / recursion (unchanged from Steps 1–2):** for each n,
`b_n = (dF/dW)_n · dFScaling_n · c_n − (dRdWOld_n)^T ψ_{n+1}` with
`c_n ≡ 1`, `ψ_{16} = 0`, `ddt = 1` (single old-state coupling) — i.e. the
Step-1 uniform recursion verbatim, only the per-step solve replaced.

**Norm (pinned):** Euclidean `‖·‖₂` in the scaled space `(op, Dr b)`
throughout the Arnoldi/SVD machinery (basis start `‖Dr b‖₂`, truncation
threshold relative to `σ₁` of the projected matrix). Acceptance residual
reported on the unscaled system as today (`‖Aψ − b‖₂ / ‖b‖₂`),
**informational for Step-3 runs** (see failure semantics below).

**Truncation rule (pinned):**
1. two-pass modified Grami-Schmidt Arnoldi on `(op, rhs = Dr b)`,
   `v₁ = rhs/‖rhs‖₂`, fixed dimension **m = 1000** (production GMRES
   converges in far fewer — observed `its=7` at step 15 — so m spans the
   converged Krylov space and beyond; memory `1000 × 67683 × 8 B ≈ 541 MB`
   keeps peak RSS ≈ 6.5 GB < the 7 GB cgroup; **m is never reduced at
   runtime** — memory failure = loud failure, not silent m-truncation);
2. Arnoldi breakdown (next basis vector norm `< 1e-12 × ‖rhs‖₂`) stops the
   basis early at dimension m′ — exact deflation, no padding;
3. upper-Hessenberg `H ∈ ℝ^{(m′+1)×m′}` from the Arnoldi relation; thin SVD
   `H = U Σ Vᵀ`; **keep `σᵢ > τ·σ₁` (strict), zero the rest**;
4. `ψ_scaled = V · Σ_kept⁺ Uᵀ (‖rhs‖₂ e₁)`; unscale `ψ = Dc · ψ_scaled`;
5. `‖rhs‖₂ = 0` ⇒ `ψ = 0` exactly (existing S2 zero-RHS guard; uniform
   `c ≡ 1` never triggers it, kept for parity);
6. route-B GMRES stopping (`rtol = 1e-12`) is **not used** (fixed-dimension
   TSVD, no iteration stopping) and the `truetol = 1e-8` check is
   **reported only** — a regularized solution is *expected* to have a large
   true residual (that is the regularization); no `adjointFail` break on
   truetol; `primalFail` logic untouched. Per-step diagnostics printed:
   `REV: S3 n=… tau=… m'=… sigma_kept=…/… trueRel=…`.

**Gate (pinned — the §4d Step-3 gate, evaluated on the four τ values):**
**PASS ⇔ `spread = (max_τ dJ − min_τ dJ) / |mean_τ dJ| ≤ 0.05`.**
(CoV = pop.std/|mean| is additionally reported for comparability with
Step 2 but is not the Step-3 gate.)

**FD truth pinned (comparison role explicit):** uniform H = 7 FD
**`2.9128943594969314e-04`** (h = 0.005 central, Step-1 `RUN: J=` record;
the sample-recombined uniform value `2.9128943737077861e-04` differs by
4.9e-9 relative and is recorded alongside — both appear in the Step-2
tables). At Step 3 the comparison is **informational**: per-τ and
grid-mean `|AD − FD|/|FD|` printed at D-c primary `1e-4` / secondary
`1e-3` together, never a bare PASS (D-c semantics unchanged). The FD
comparison becomes a *gate* at Step 4, where §4d already gates "every cell
against the FD truth for that H".

**Failure handling:** `spread > 5%` ⇒ **Step 3 FAIL**; `spread ≤ 5%` ⇒
**Step 3 PASS** (τ-stability), D-c comparison reported as pinned above. In
either case Step 3 is not re-run or redefined; the pre-registered six-step
order then continues to Step 4 (H × τ grid; FD truths for H = 10, 15 via
the Step-1 machinery extension as pre-registered in §4d).

**Implementation:** another NEW study driver — copy of
`d4_s2_adr_reverse_taper.py` with the `solver.solve()` call replaced by
the pinned TSVD path plus a validated `D4_S3_TAU ∈ {1e-2, 1e-4, 1e-6, 1e-8}`
env (the driver refuses any other value); analysis = NEW
`d4_s3_analysis.py` implementing exactly the pinned gate formula.
`d4_g5_adr_reverse.py`, `d4_s2_*`, all gate scripts and all OpenFOAM
sources byte-identical; all changed lines marked `S3` for the diff audit.
Same hard constraints: SHA1Digest deleted before every AD run, ≤1 reverse
job at a time, container-local case, no commits, status words unchanged.

**Amendment A (2026-10-22 — added before any Step-3 number existed;
user-approved staged route):**

- **Run order / staging:** sequential in pinned order **τ = 1e-2 first**;
  the remaining three (`1e-4`, `1e-6`, `1e-8`) launch only after the
  engagement read-out of run 1 (grid and gates otherwise unchanged). Fresh
  out dirs: `logs/stageA/s3_tau1em{2,4,6,8}`, logs
  `logs/stageA/s3_rev_tau1em{2,4,6,8}.log`, `CHUNK=0`.
- **Engagement rule (validity of the τ-grid):** run 1 (τ = 1e-2, the
  harshest filter) is also the mechanism probe. **Engaged ⇔ at least one
  reverse step reports `sigma_kept ≤ 0.95·m′`** (≥5% of the m′ singular
  values dropped) in its `REV: S3` diagnostics. Engaged ⇒ continue the
  full grid as pinned, evaluate the spread gate normally.
- **Inoperative rule:** if **no step** drops ≥5% of `m′` at τ = 1e-2,
  the truncation never engages ⇒ a `spread ≤ 5%` would be vacuous. The
  grid is then declared **INOPERATIVE — Step-3 gates NOT evaluated
  (neither PASS nor FAIL)**, recorded as no-evidence for the τ-stability
  question (diagnostic retained: local near-null contamination not
  implicated through Krylov-reachable directions). The next step (Step 4
  with its H = 10, 15 FD extension, or Step 6 branch A/B) is a **user
  decision point, recorded before any further number exists** — not a
  silent continuation and not a redefinition of Step 3.

## Step-3 execution record (2026-10-22 — recorded after the fact; before any Step-4 number existed)

**Gate status: NOT EVALUATED (neither PASS nor FAIL) — partial grid, no dJ
fabricated.** User decision recorded 2026-10-22 before any Step-4 number
existed: **record partial → Step 4** (alternatives considered and declined:
complete the pinned grid ~7 h for a fore-ordained spread FAIL; post-number
amendment to preconditioned TSVD).

| tau | status | evidence (REV lines, logs/stageA/s3_rev_tau1em*.log) |
|---|---|---|
| 1e-2 | ABORTED (user directive) | n=15,14: `trueRel=1.000e+00`, `sigma_kept=934/1000` (Amendment-A ENGAGED), `dJ_step=-4.36e-17 / -2.13e-16` (roundoff floor) |
| 1e-4 | ABORTED (user directive) | n=15: `trueRel=1.000e+00`, `sigma_kept=991/1000`, `dJ_step=-1.7136809498217586e-11` vs S1 baseline `+1.4986403061035161e-05` |
| 1e-6 | CLOSED at n=15 (user decision) | no truncation (`sigma_kept=1000/1000`, `smin=9.899e+01 > tau*sigma1=3.153e+01`), `trueRel=2.160e+01`, `dJ_step=+3.2031985154005655e-07` = 2.1% of baseline |
| 1e-8 | NOT RUN | would duplicate 1e-6 (threshold 0.315 < smin → identical solve) |

**Root cause (evidence-backed; no code defect):** synthetic probe
(n=2500, cond 2.4): TSVD ≡ GMRES at 4.2e-15, independent core ≡ driver
bitwise; E4 (cond 1e5): TSVD tau=1e-6 `trueRel=9.9e-07` vs preconditioned
GMRES `5.5e-12`. Live `kappa(H_hat)=3.153345e+07/9.899e+01≈3.2e5` ⇒ the
pre-registered **unpreconditioned** m=1000 Arnoldi under-solves (~2% of the
term; S2's GMRES reached 3.6e-11 in 7 its only because of ASM-ILU), and the
non-normal live spectrum puts b's mass below sigma≈3153 so tau<=1e-4
truncation annihilates psi entirely (dJ at roundoff). Engagement (Amendment
A) WAS satisfied; the tau-stability question has **no evidence either way**.

Artefacts: `logs/stageA/s3_rev_tau1em{2,4,6}.log` (S3_ABORTED/S3_CLOSED
annotations), `logs/stageA/s3_vs_s2.diff`, `logs/stageA/s3_selftest.txt`;
scripts `d4_s3_tsvd_reverse.py`, `d4_s3_tsvd_selftest.py`,
`d4_s3_analysis.py`. Carried into Step-4 pre-registration: **the solver /
preconditioner must be pinned there, pre-Step-4-numbers.**

## Step-4 pre-registration (2026-10-22 — written before any Step-4 number existed)

**Lineage.** Step-3 recorded NOT EVALUATED (§"Step-3 execution record");
user decision 2026-10-22 → continue to Step 4. The three design choices
below were made by the user **before any Step-4 number existed**:
**preconditioned Krylov solver**; **lag-L = psi-propagation cap**;
**~36–40 h budget tier (H=7 core + H=5 plateau)**.

### Solver (pinned)
- Every Step-4 AD cell: **right-preconditioned Krylov** on the scaled
  operator `op = Dr·(∂R/∂W)ᵀ·Dc` (rowcol scaling as S2/S3), preconditioner
  **ASM overlap 3 + sub-ILU (petsc, rcm, levels 2)** — byte-identical to
  S2's GMRES PC — applied on the right: Arnoldi on `op·M⁻¹`,
  `v₁ = rhs/‖rhs‖`, `m = 1000`, two-pass MGS, deflation
  `‖w‖ < 1e-12·‖rhs‖` (S3 machinery reused; `ψ = Dc·M⁻¹·(V·y)`).
- Regularization = SVD filters on the projected (m+1)×m Hessenberg, with
  per-step `σ₁` = leading singular value of that projected H:
  - **λ (Tikhonov):** `t_i = σᵢ/(σᵢ²+λ)·gᵢ`, `λ = λ_rel·σ₁`,
    `λ_rel ∈ {1e-2, 1e-4, 1e-6, 1e-8}` (relative form pinned: σ₁ varies
    ~0.4% step to step; scale-invariant by construction).
  - **τ (TSVD):** keep `σᵢ > τ·σ₁` strict, `τ ∈ {1e-2, 1e-4, 1e-6, 1e-8}`.
  - **none (baseline):** `t = g/σ` (plain LS on the Krylov space).
- trueRel informational (no adjointFail break); per-step print
  `REV: S4 n= cell= kept= trueRel=` (+ S3DIAG-style spectrum line).
- **Built-in validity gate:** baseline cell B0 (H=7, uniform, no
  regularization) must reproduce `dJ/dα = 1.0758752333293823e-02`
  (S1/S2 uniform) with relative error ≤ 1e-6, else the driver is invalid →
  STOP, study record, no cell results consumed.

### lag-L (pinned definition; user-approved; original was chat-only)
`L` = psi-propagation cap: in the H-window reverse sweep (n = 15 down to
15−H+1), **omit the `−(dRdWOld)ᵀψ_{n+1}` term from `b_n` iff (15−n) ≥ L**
(psi then solves the local objective term only for those steps).
`L ∈ {2, 3, 7}`; at H = 7, `L = 7` never triggers (no step has 15−n ≥ 7 in
window) ⇒ recursion-control cell ≡ baseline recursion.

### Cells (27 AD cells + FD extension), sequencing, ~40 h serial
| stage | content | cells | cost |
|---|---|---|---|
| **4a** | FD extension H=10,15 (Step-1 h-sweep machinery, partial-window weighting: steps 15..6 / 15..1); gates: FD 25% rule per H; yields FD truths | 0 AD | ~1–2 h (primal, cheap) |
| **4b** | H=7 core, uniform taper: B0 baseline; λ×4; τ×4; L∈{2,3,7} | 12 | ~20 h |
| **4c** | H=7 cross-fill at winning λ* (= argmin relErr vs FD₇; ties → smaller λ_rel): hann×λ*, halfcos×λ* | 2 | ~3 h |
| **4d** | H=5 plateau: 3 tapers × λ_rel×4 | 12 | ~14 h |
| **4e** | bitwise repeat (Step-5.5) of the final reported candidate cell — runs only after Step-5 selects it | 1 | ~1.2 h |

- Per-cell gate vs the FD truth for that H (§4d): `|AD−FD|/|FD| ≤ 1e-4`
  primary, `≤ 1e-3` secondary with h-consistency; both printed; D-c
  semantics unchanged; status words study/proposed; **never a bare PASS**.
  FD truths on file: FD₅ = 1.3170437256349032e-04, FD₇ =
  2.9128943594969314e-04; FD₁₀, FD₁₅ produced by 4a.
- Execution: NEW driver `d4_s4_reg_reverse.py` (copy of S3 driver + S4
  blocks, audit diff); fresh OUT `logs/stageA/s4_*`; one reverse job at a
  time; SHA1Digest delete before every run; INIT pins (primalFail=0,
  J = 208.00146013851761 bitwise); never bare python.
- Failure handling: runner crash → study-bug fix + record; cell D-c FAIL →
  cell excluded from plateau candidacy (not abortive); B0 validity failure
  → STOP. Step-5 evaluation uses its own pre-registration (§ Step 5,
  unchanged) on the cells produced here; Step-3 is not redefined by any of
  this.

### Step-4a execution record (2026-10-22 — after pre-registration, before any AD cell)
- `d4_s1_setup_window.py /tmp/stage3/probe_stageA 10` → `probe_stageA_h10`
  (window steps 6..15); `d4_s1_run_fd.sh` sweeps complete, all
  `primalFail=0`.
- H=15: window setup correctly refuses (H outside (0,15)) — the H=15
  window *is* the base case, so the sweep ran on `probe_stageA` directly
  (first attempt's failed log overwritten by the valid run).
- **FD₁₀ = 6.5084264804227132e-04, 25% rule PASS** (worst pair rel 1.3e-03);
  **FD₁₅ = 1.5434504348377232e-03, 25% rule PASS** (worst pair rel 1.2e-02).
  FD anchor now on file for all four H (monotone: 1.317e-4, 2.913e-4,
  6.508e-4, 1.543e-3 for H = 5, 7, 10, 15).
- Artefacts: `logs/stageA/s1_fd_h{10,15}_*.log`,
  `logs/stageA/s4a_fd_analysis_h{10,15}.txt`.
- Next: 4b — build `d4_s4_reg_reverse.py` (preconditioned Krylov + λ/τ
  filters + L-cap; S3 machinery reused), B0 validity gate first.

### Step-4b B0 execution record (2026-10-23 — first Step-4 AD cell; pre-registered failure handler applied)
- Launch (restart-file §5(2) template): `D4_S4_CELL=B0
  D4_S2_TAPER=uniform D4_G5_STEPS=7` on `/tmp/stage3/probe_stageA_h7`
  → OUT `logs/stageA/s4_B0_h7_uniform`, log
  `logs/stageA/s4_rev_B0.log`. Run completed cleanly: 7 reverse steps
  (n=7..1), `kept=1000/1000` every step, S4DIAG κ(Ĥ)≈1.1–2.2,
  per-step `trueRel` 3.0e-15…1.4e-07, `SWEEP_DONE elapsed=12825.7s`
  (3.56 h), `J(ADR primal)=97.067669842412656`.
- **Gate (pre-registered B0 validity check):** `REV: S4_B0_CHECK
  dJ/dalpha=-0.025424359433930642 ref=0.010758752333293823
  rel=3.363e+00 FAIL(driver invalid)` → **STOP, study record, no cell
  results consumed.** No other Step-4 cell launched; nothing
  downstream (4b remainder, analysis, 4c/4d, Step-5, 4e) started.
- Diagnosis (evidence; no pre-registered number, gate, or cell set
  changed): the cell executed on the truncated window case, but the
  B0 reference requires the base case — reference
  `s1_h7/g5_adr_reverse_partial.txt` = `steps=15`
  `J=208.00146013851761` `partial=1` vs actual `steps=7` `J=97.06…`
  `partial=0`; INIT pin "J = 208.00146013851761 bitwise" violated;
  lag-L window pre-registered as "n = 15 down to 15−H+1"; sanity hint
  expects first term `n=15 ≈ +1.4986403061035161e-05` (actual first
  term `n=7 = -3.102854120213588e-04`); frozen S3 runs show
  `case=/tmp/stage3/probe_stageA` + `PARTIAL sweep (D4_G5_STEPS=7,
  n=15..9)`. Wrong case entered via the restart-file §5(2) template
  and the S4 driver docstring example (both named `probe_stageA_h7`);
  the 2026-10-22 in-case pre-flight had correctly used the base case.
- Measured cost (the §5(4) trigger): 3.56 h per 7-step cell ⇒ 4b ≈ 43 h
  vs the ~20 h pre-registered row — recorded; budget decision pending
  until B0 is resolved.
- Proposed (not executed — user decision required): relaunch B0 on
  `/tmp/stage3/probe_stageA` with `D4_G5_STEPS=7` (⇒ n=15..9 window),
  checking INIT J bitwise, `PARTIAL sweep n=15..9`, first term n=15 ≈
  +1.4986403061035161e-05, then the unchanged gate vs
  1.0758752333293823e-02 (rel ≤1e-6).
- Update (2026-10-23, same session; user-approved): B0 **relaunched**
  on the base case with identical env (`D4_S4_CELL=B0`,
  `D4_S2_TAPER=uniform`, `D4_G5_STEPS=7`, case
  `/tmp/stage3/probe_stageA`, OUT `s4_B0_base_uniform`, log
  `s4_rev_B0_base.log`). Launch-time pins all satisfied: INIT
  `J(ADR primal)=208.00146013851761` bitwise, `PARTIAL sweep
  (D4_G5_STEPS=7, n=15..9)`, taper H=7 window i=n-9 (n=9..15, c=1).
  Failed run preserved (`s4_B0_h7_uniform/`, `s4_rev_B0.log`);
  gate re-evaluation pending sweep end (expected first term n=15 ≈
  +1.4986403061035161e-05, then unchanged `S4_B0_CHECK` rel ≤1e-6).
- Close (2026-10-23 ~14:10, user directive): container stopped —
  attempt 2 killed mid n=13 after verified steps n=15,14 (`dJ_step`
  +1.4986403061035238e-05 rel≈5e-13 vs S1 baseline sanity, and
  +3.0306845931552099e-05; `partial_total=+4.529324899258734e-05`).
  No checkpoint (`save_ckpt` only under `D4_G5_CHUNK>0`; OUT empty);
  partial log `s4_rev_B0_base.log` preserved as the record. B0 gate
  remains UNEVALUATED for the corrected configuration; fresh relaunch
  (attempt 3) is the first action of the next session per
  `RestartOpenCOde_MiMo_session_24Oct2026.md`. Attempt-1 FAIL record
  and this record stand; no cell results consumed anywhere.
- **Attempt 3 (2026-10-28 — GATE PASS; driver valid).** Fresh relaunch
  per the handover §4(1)/(4) template: base case
  `/tmp/stage3/probe_stageA`, `D4_S4_CELL=B0 D4_S2_TAPER=uniform
  D4_G5_STEPS=7`, OUT `s4_B0_base_uniform` (cleared; was empty), log
  `s4_rev_B0_base2.log` (attempt-1 `s4_rev_B0.log` and attempt-2
  `s4_rev_B0_base.log` frozen, never overwritten), SHA1Digest deleted,
  no `D4_G5_RESUME`, launched 2026-10-28 ~07:51. Launch pins verified
  bitwise: `J(ADR primal)=208.00146013851761`,
  `PARTIAL sweep (D4_G5_STEPS=7, n=15..9)`, TAPER uniform n=9..15
  c=1.0. Every step matched the S1 baseline terms (n=15
  +1.4986403061035238e-05 rel≈5e-13; n=14 +3.0306845931552099e-05;
  n=13 +4.5866081874764629e-05; n=12 +6.1558097416523493e-05;
  n=11 +7.7335960191752976e-05; n=10 +3.1302373220850623e-03;
  n=9 +7.3984616439154187e-03). `SWEEP_DONE elapsed=12955.2s`
  (3.60 h). **Gate: `REV: S4_B0_CHECK dJ/dalpha=0.01075875235447611
  ref=0.010758752333293823 rel=1.969e-09 PASS`** (rel ≤ 1e-6) → the
  S4 driver is valid under the registered (unamended) configuration;
  result file `s4_B0_base_uniform/g5_adr_reverse_partial.txt`
  (`cell=B0`, `b0_check_rel=1.969e-09`, `steps=15 partial=1`,
  `m=1000 pc=asm mode=ls`). Artifacts: `s4_rev_B0_base2.log`,
  `s4_B0_base_uniform/`.
- **Budget STOP (pre-registered cost trigger, applied).** Measured
  3.56/3.60 h per 7-step cell ⇒ 4b ≈ 43 h vs the ~20 h registered row
  (~36–40 h tier); full 27-cell plan ≈ 90–100 h. Options A (accept) /
  B (early Krylov stop) / C (trim) presented; see the amendment below.

### Pre-registration amendment (2026-10-28 — user-approved; written before any amended cell ran)
User approval recorded in the 2026-10-28 session (B + C package as
proposed, after the status brief; the B0 attempt-3 PASS above precedes
this approval and ran under the original registration; no λ/τ/L cell
has ever been launched under either registration).

**B — residual-based early Krylov stop (solver amendment).**
- Rule: inside `solve_reg`'s Arnoldi loop, after each iteration k,
  recompute the cell's own filtered solution `t` on the current
  (k+1)×k projected Hessenberg and stop at the first k with
  `scaled_res = ‖H·t − β e₁‖/β ≤ RTOL = 1e-12` (the S2 GMRES-style
  rule). `m′` is recorded per step in the existing
  `REV: S4 n= … m'= …` line. Fallback unchanged: full `m = 1000`
  iterations if the threshold is never reached — `m = 1000` remains
  the pinned maximum; two-pass MGS, deflation `1e-12·‖rhs‖`, filters,
  rowcol scaling all unchanged.
- Implementation: edit to `d4_s4_reg_reverse.py` (the audited driver)
  — **explicitly user-approved 2026-10-28**; `d4_s4_reg_selftest.py`
  must be rerun and its output saved to a NEW file (`s4_selftest.txt`
  preserved); the audit diff vs frozen S3 is regenerated as a NEW
  artifact (`s4_vs_s3.diff` preserved).
- **Validity gate for the amended driver: B0 re-run under the amended
  rule must still satisfy `S4_B0_CHECK` rel ≤ 1e-6 vs
  1.0758752333293823e-02 before any other cell launches.** That re-run
  also measures the achieved `m′`/step and the real per-cell saving.

**C — trimmed cell set (cells amendment).**
| stage | registered | amended | dropped |
|---|---|---|---|
| 4b (H=7) | B0 + λ×4 + τ×4 + L2,L3,L7 (12) | B0 (done, gate PASS) + **λ×4** (lam1em2,4,6,8) | τ×4; L2, L3, L7 |
| 4c (H=7) | 2 (hann×λ*, halfcos×λ*) | unchanged (2) | — |
| 4d (H=5) | 12 (3 tapers × λ×4) | **8: uniform + hann × λ×4** | halfcos×λ×4 @ H=5 |
| 4e | 1 | 1 | — |
- Rationale (Step-5 feasibility preserved): the plateau conditions
  (§ "Step 5") reference taper × λ × two consecutive H — ≥2 tapers ×
  the full λ set remain at each of H=5 and H=7; τ/L cells and
  halfcos@H=5 are not needed by any Step-5 condition; L7 ≡ B0 by
  construction at H=7 (identical outputs expected — observation, not
  a gate); halfcos remains exercised at H=7 via 4c. Sequencing, the
  λ* = argmin relErr vs FD₇ rule (ties → smaller λ_rel), and all D-c
  gates are unchanged. Status: study; remaining 15 cells ≈ 45 h before
  B savings (measured on the amended B0 re-run).

### B0 validity re-run under the amended rule (2026-10-28 — gate PASS;
### amendment B active)
- **Execution:** driver edit applied to `d4_s4_reg_reverse.py`
  (`D4_S4_EARLY` env, default 1; loop-level filtered-solution residual
  check; `REV: S4EARLY` line; banner `REV: S4 early-stop …`). `py_compile`
  clean. **Selftest reruns (NEW outputs, `s4_selftest.txt` preserved):**
  `s4_selftest_earlystop.txt` **22/22 PASS** (amended defaults) and
  `s4_selftest_earlystop_off.txt` **22/22 PASS** (`D4_S4_EARLY=0`,
  legacy path). Relaunch: base case, `D4_S4_CELL=B0`,
  `D4_S2_TAPER=uniform`, `D4_G5_STEPS=7`, OUT `s4_B0_base_es_uniform`,
  log `s4_rev_B0_base3.log`, launched 2026-10-28 12:24:44, SHA1Digest
  deleted, no RESUME. (Wall clock spans the user's ~1 h lid-closed
  window — docker paused with the laptop — so `elapsed` is an upper
  bound on compute time.)
- **Early-stop evidence (amendment B):** every step stopped
  well below the pinned max — `m′ = 7, 5, 6, 4, 6, 4, 4` for
  n=15..9 (`REV: S4EARLY … scaledRes` 8.6e-14 … 5.3e-13, all ≤ rtol
  1e-12; trueRel 1.5e-11 … 4.7e-10 informational; σ₁ = 1.005…1.250 —
  the near-identity projected spectrum noted in the runbook).
- **Terms:** every step matched the S1 baseline to rel ≲ 1e-12
  (n=15 `+1.4986403061035218e-05` vs `+1.4986403061035161e-05`,
  rel ≈ 4e-13; n=14 … n=9 likewise).
- **Gate (quoted):** `REV: S4_B0_CHECK dJ/dalpha=0.010758752333340225
  ref=0.010758752333293823 rel=4.313e-12 PASS` — rel ≤ 1e-6 vs the
  pinned reference ⇒ **the amended driver is valid**; cells may launch.
  Result file `s4_B0_base_es_uniform/g5_adr_reverse_partial.txt`.
  `SWEEP_DONE elapsed=14342.4s` (includes the pause; see above).
- Next: trimmed 4b λ×4 in pre-registered order (lam1em2 → 4 → 6 → 8),
  one reverse job at a time, then `d4_s4_analysis.py` → λ*.

### Step-4b (trimmed λ cells) execution record (2026-10-28 — started)
- lam1em2 launched 16:30 per the amended table (base case,
  `D4_S2_TAPER=uniform D4_S4_CELL=lam1em2 D4_G5_STEPS=7`, OUT
  `s4_lam1em2_h7_uniform`, log `s4_rev_lam1em2.log`); launch pins
  verified (J bitwise, PARTIAL n=15..9, TAPER uniform, early-stop
  banner `D4_S4_EARLY=1`). Running at session close (mid step-1
  Arnoldi, no `S4EARLY` yet — see runbook session entry). Cells
  lam1em4/6/8 and the analysis/λ* step follow; 4c/4d use the
  amendment-C taper/H OUT+log naming (`s4_<CELL>_h7_<taper>` /
  `s4_rev_<CELL>_h7_<taper>.log`; `s4_<CELL>_h5_<taper>` /
  `s4_rev_<CELL>_h5_<taper>.log`).
