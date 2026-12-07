# Session Handover — historical archive; current state 2026-11-03

> **CURRENT RESTART (2026-11-03).** The entries below are historical.
> For an agent-agnostic, self-contained status, live-job checks, exact
> continuation steps, constraints, and paste-ready prompt, read
> `/Users/lbosc/dafoam-source-docker/RestartOpenCOde_MiMo_session_03Nov2026.md`.
> H=5 lam1em2 uniform completed (`dJ/dalpha=2.0610595767556498e-4`,
> SWEEP_DONE 11160.5 s). The serial queue stopped before the next case
> (exit 127: missing `./scripts/d4_adr_env.sh` because it did not `cd
> /workspace`). No case or queue is running. User requested no further
> case runs in this session. Tomorrow, inspect the queue/logs/processes
> and follow the corrected serial restart procedure in the prompt.

> **SESSION STATE MOVED (2026-10-29, re-issued at close).**
> Do not restart from this file (nor from the 21Oct/13Oct restart
> prompts referenced below — all superseded). **Restart from
> `RestartOpenCOde_MiMo_session_30Oct2026.md` §6** — six-step
> adjoint-decision protocol, Step-4b λ cells in progress: lam1em2 DONE
> (dJ/dalpha=-0.00028861340488430074, full m'=1000, ~5.3 h/cell),
> lam1em4 RUNNING at close 2026-10-29 17:15; then lam1em6 → lam1em8 →
> analysis/λ* → 4c/4d → Step-5 → 4e. Everything below this banner is
> historical, kept for evidence only.

> **SESSION STATE MOVED (2026-10-19, re-issued at close; updated 2026-10-20).**
> Do not restart from this file. State at close 2026-10-20: the reconstruction
> repair AND Fix #2 (`readStateVars` oldTime pre-materialization) are
> **implemented, built, locally validated** (G2/T1/T2/T3 PASS after the
> fix #2 rebuild; M0→S flip eliminated). T5 short-window reverse sweep
> **NOT PASS** — user-stopped at n=8 (dual amplification persists);
> accounting audit of the driver: CLEAN. See runbook "Session 2026-10-20"
> (repair validation, Fix #2, T5 sections).
> **Restart from `RestartOpenCOde_MiMo_session_21Oct2026.md` §0** — next
> work is the pre-registered six-step adjoint-decision protocol (FD anchor →
> taper → regularization → horizon grid → plateau decision → NILSS/NILSAS or
> frozen-closure mean branch). Frozen-mean design note + protocol exist in
> chat only (persist pending user approval). G5/G6 remain pending. No
> ADR-support claim until G5 passes. Everything below this banner
> is historical, kept for evidence only.

> **SESSION STATE MOVED (2026-10-12, re-issued at close).** Do not restart from
> this file's §0 block below: it describes a state that has since been superseded
> (route-B Krylov solves the reverse sweep; checkpoint/resume PASSED bitwise; the
> G5 chunked campaign is PAUSED at 5/10 chunks = 50/100 steps (user decision
> 2026-10-12; R6 deferred); **Part IV Prompt 16 (moment transport) is implemented
> and T1–T4 all PASS; P17 is gated on user approval**). **Restart from
> `RestartOpenCOde_MiMo_session_13Oct2026.md` §0** and
> `dacontrailfoam_agent_prompt_sequence_13Oct2026.md`. Everything below this banner
> is the 2026-10-06 historical record, kept for evidence only.

> **This file supersedes the 2026-10-05 and 2026-10-02 handovers** (full
> evidence for those days lives in `DAContrailFoam_runbook.md` → Phase D4).
> Gate definitions: `DAContrailFoam_phaseD4_adr_audit.md` §9 (G1 line 181,
> G2 185, G3 189, G4 195, **G5 199 = acceptance**, G6 record).
> **No "ADR support" claim anywhere until G5 passes.**

---

## 0. PASTE THIS AT THE START OF TOMORROW'S SESSION

```
[STOP — 2026-10-12: this 2026-10-06 block is historical. Paste §0 of
RestartOpenCOde_MiMo_session_13Oct2026.md instead; it carries the current
checkpoint/chunk state, the P16/T1-T4 results, and the binding gate rules.]

Resume Phase D4 of DAContrailFoam from work/src/dafoam/DAContrailFoam_session_handover.md
(2026-10-06 end of day). Read that file first, then the runbook section
"Session 2026-10-06 (later)" in DAContrailFoam_runbook.md.

Where we are: G1/G2/G3 PASS (G2 re-run bitwise after the D-a rebuild), G4/G4b
done, G5 FD side PASS. D-a/D-b/D-c were pre-registered and resolved; D-a was
implemented (T snapshot/restore = verified correct; fvm PC = proven harmful,
still to be reverted). The ADR adjoint sweep is blocked because the matrix-free
shell operator A = dRdW^T fails GMRES under every preconditioner, and we
localized the fault to the U (momentum) block of the tape.

Two open items, in this order:
(a) tape-invalidation landmine: any calcResiduals()/getResiduals() between
    shell matvecs makes the shell return exact zeros because
    globalADTape4dRdWTInitialized stays 1 while the tape is dead. Fix = reset
    that flag in DASolver::calcResiduals, ::updateStateBoundaryConditions and
    ::updateOFFields so the next matvec re-records.
(b) audit DADynamicKEqn's tape path (correctNut() runs inside the tape; Ck/Ce
    have ReLU clips, KK.clamp_min, pow(KK,1.5), and a /+VSMALL division) for
    the wrong ∂kRes/∂U column.

Rules: no bare `python` (use ./scripts/d4_adr_env.sh), quote globs in the
container zsh, `find /tmp/stage3/<case>/dynamicCode -name "*SHA1Digest*" -delete`
before every AD run, rebuild with work/scripts/d4_rebuild_dasolver.sh and
RE-RUN G2 bitwise parity after every rebuild. Do not retry ILU/LU on the PC
matrices (OOM, exit 137). Nothing is committed.
```

---

## 1. Where things stand

| gate | status | evidence |
|---|---|---|
| **G1** ADR compile + init + 100-step primal | **PASS** | `logs/g1_gate_official.log` |
| **G2** residual parity orig vs ADR | **PASS (re-run after the D-a rebuild)** — `max_abs_diff=0`, `0/950516`, `norm2=5205369.2529319227`, `absmax=1400533.6289946034` | `logs/g2_compare.log`, `d4_g2_residual_parity.py` + `d4_g2_compare.py` |
| **G3** checkpoint/replay integrity | **PASS** — round trip rel 3.35e-16 | `logs/g3_replay.log` |
| **G4** derivative plumbing (α = jet velocity scale, patchVar) | **DONE** — zero C++ changes | runbook "G4 mechanism and case matrix" |
| **G4b** non-smooth instrumentation | **DONE**, physics-neutral | `logs/g5_g4b.log` |
| **G5** acceptance | **FD side PASS** (R1–R4, G7, step-size consistency). **AD side not evaluable** — no converged adjoint yet. | `logs/g5_analysis.log` (canonical table) |
| **G6** record | blocked on G5 | — |

**G5 FD numbers (unchanged):** `J0 = 208.015822339389359` (full mesh);
`dJ/dα = 1.744280e-02 / 1.743923e-02 / 1.743741e-02` at
`h = 0.005 / 0.01 / 0.02`. SNR = **FAIL (literal rule)** at every h
(sigma_J 7.317205e-03 K, threshold 5.174046e-02 K, N_eff 2.9) — reported
as FAIL, never dropped.

## 2. Decisions — RESOLVED and pre-registered (read the block in the runbook)

Written in the runbook **before any valid AD number existed**; nothing may be
relaxed after the fact.

- **D-a = APPROVED, both C++ fixes**, zero-C++ convention waived *for these
  two changes only*, G2 must stay bitwise after every rebuild (it did).
  Fix 1 = T snapshot/restore — **verified correct** by an independent FD
  arbiter. Fix 2 = `calcPCMatWithFvMatrix` — **proven harmful, still to be
  reported/reverted.** Fix 3 = `DADynamicKEqn::getFvMatrixFields`.
- **D-b = OPTION A (coarse 9,870-cell mesh)** for G5, resource-driven and
  decided before any AD number exists. Full-mesh FD stays on file as the
  reference; its AD sweep is deferred to a ≥32 GB machine.
- **D-c = primary strict `≤1e-4`** vs the h=0.005 central difference,
  **secondary clip-relaxed `≤1e-3`** always printed alongside and labelled
  resource/noise-qualified; SNR reported as literal-rule FAIL. R1–R4, G7,
  step-size consistency remain hard requirements.

## 3. What was established today (2026-10-06, later sessions)

**Approved order was: option 2 (AD-side PCs) first, then option 1 (chase the
k/U discrepancy).**

**Option 2 — DONE, ALL FAILED** (`logs/g5_pc_ad_side.log`, 150 its, reason −3):
shell+diag(F) 0.9994 · row-scaled shell+colnorm 0.9530 ·
row-scaled shell+pc_rdm 1.0134 · row-scaled shell+diag·dr 1.1018.
Control: **`full_pc` + Jacobi converges to 2.20e-05** ⇒ the problem is
structural, not scaling. Singular values: shell σmin 3.62e-01 (not singular).

**Option 1 — three findings** (all logs `work/logs/g5_*`):

1. **The shell is not additive:** `1.435e-05` vs `2.67e-16` for `full_pc`.
   Deterministic, input-preserving, writes all outputs, `A(0)=0`, exactly
   degree-1 homogeneous ⇒ a homogeneous-but-non-additive map, which breaks
   Arnoldi.
2. **Fault localized to the U output:** 6554–6804 of 29610 components,
   cells 938–9869, 892 runs. `A(v1)_U` is **482×** `F(v1)_U`
   (1.4456e+06 vs 2.9969e+03). k-only seeds alone carry that magnitude.
3. **Independent Python central-difference arbiter works and convicts both
   sides** (`tmp_fd_u.py`, `tmp_fd_kcheck.py`): arbiter round-trips U exactly
   and the U–U diagonal agrees three ways (1.520 / 1.494 / 1.500).
   **T rows match to 1e-10…1e-12** (validates the T fix).
   But `∂kRes/∂U`: AD 1.25e-05 (comp0) / **−2.893** (comp2) vs arbiter
   2.26e-07 / 3.00e-10, and the DAFoam FD matrix returns **the identical
   −1.629143e-03 for all three components** (coloring contamination).

## 4. The two open items (tomorrow's work)

### (a) Tape-invalidation landmine — cheap, do first

Calling `getResiduals()` / `calcResiduals()` **between** shell matvecs makes
the shell return **exactly `0.000000e+00`** where it returned nonzero a moment
earlier (`tmp_fd_u.py`, `logs/g5_fd_u.log`). Only
`DASolver::solveLinearEqn` (`DASolver.C:1226`) resets
`globalADTape4dRdWTInitialized`; `calcJacTVecProduct` calls
`globalADTape_.reset()` at `DASolver.C:1905` with nothing re-arming it.

**Fix (3 one-line changes):** set `globalADTape4dRdWTInitialized = 0` in
`DASolver::calcResiduals`, `DASolver::updateStateBoundaryConditions` and
`DASolver::updateOFFields` — the next matvec then re-records
(`dRdWTMatVecMultFunction` at `DASolver.C:1464` already does this when the flag
is 0). This also removes the known false-KSP-convergence mode
(1e-21 in 1 iteration, |sol|=3.41e7).

### (b) `DADynamicKEqn` tape-path audit — suspects for the bad `∂kRes/∂U`

`updateIntermediateVariables()` → `correctNut()` executes **inside** the tape
(via `updateStateBoundaryConditions`). Inside `Ck`/`Ce` there are
`0.5*(mag(x)+x)` ReLU clips (`DADynamicKEqn.C:44,71`), `KK.clamp_min(SMALL)` /
`max(KK, Zero)` (`:69,312`), `pow(KK,1.5)` (`:65`) and
`filter_(magSqr(MM)) + VSMALL` (`:41`, VSMALL ≈ 1e-300 → catastrophic
amplification if `MM ≈ 0`). All branches are fixed at record time, so these
cannot alone make the tape non-linear, but they are the prime suspects for the
wild `∂kRes/∂U` column. Also re-read the U path
(`DAResidualContrailFoam.C:140–146`, looks right: `URes_ = (UEqn & U_) +
fvc::grad(p_)`, `UEqn.relax(1.0)`).

**Success criteria after (a)+(b):** `tmp_linearity.py` additivity drops to
~1e-16 **and** `tmp_sigma_test.py` shows shell+diag/full_pc converging.

## 5. Exact restart commands (host is zsh — quote everything)

```bash
# 0. sanity: container up, scripts visible
docker exec dafoam-dev bash --noprofile --norc -c 'ls /workspace/scripts | head'

# 1. rebuild after any C++ edit (0 errors required, then G2 MUST re-run)
work/scripts/d4_rebuild_dasolver.sh
# G2 bitwise parity
docker exec dafoam-dev bash --noprofile --norc -c 'cd /workspace && \
  D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python scripts/d4_g2_residual_parity.py ... ; \
  D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python scripts/d4_g2_compare.py ... '

# 2. dynamicCode rule BEFORE every AD run
docker exec dafoam-dev find /tmp/stage3/probe_coarse/dynamicCode -name '*SHA1Digest*' -delete

# 3. additivity + GMRES verification (the two success criteria)
docker exec dafoam-dev bash --noprofile --norc -c 'cd /workspace && \
  D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python scripts/tmp_linearity.py \
  /tmp/stage3/probe_coarse > /workspace/logs/g5_linearity.log 2>&1; echo "EXIT=$?" >> /workspace/logs/g5_linearity.log'

docker exec dafoam-dev bash --noprofile --norc -c 'cd /workspace && \
  D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python scripts/tmp_sigma_test.py \
  /tmp/stage3/probe_coarse > /workspace/logs/g5_sigma.log 2>&1; echo "EXIT=$?" >> /workspace/logs/g5_sigma.log'

# 4. canonical G5 gate table (seconds)
docker exec dafoam-dev bash --noprofile --norc -c 'cd /workspace && \
  D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python scripts/d4_g5_analysis.py \
  --logdir /workspace/logs > /workspace/logs/g5_analysis.log 2>&1; \
  echo "EXIT=$?" >> /workspace/logs/g5_analysis.log'
```

## 6. Where everything lives

- Repo `work/src/dafoam`, branch `feature/contrailfoam-primal-wrapper`, HEAD
  `cfb88d5` + **uncommitted** edits (runbook, handover, gate scripts).
  **Commit only on explicit request.**
- Container `dafoam-dev`, 10 cores, ~7 GB cgroup, **no swap, no MPI** ⇒
  `PC_ASM` = single subdomain = global ILU. Host `work/` = container
  `/workspace/`; scripts `work/scripts/` = `/workspace/scripts`; logs
  `work/logs/` = `/workspace/logs`.
- **Environment:** `D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python …`; never a
  bare `python`; `rm -rf <case>/dynamicCode` when `WM_AD_MODE` changes.
- **Cases are container-local** `/tmp/stage3/` — lost if the container is
  recreated. Present: `probe_coarse` (9,870 cells / 100 steps, holds
  `full_pc.bin`, `pc_rdm.bin`, `pc_rdm_fvm.bin`, `b_real_dfdw.npy`,
  `sol_real_nofvm.npy`), `probe_rev100`, `d4_g5_adr`, the FD/G4b set.
  Rebuild any probe with
  `d4_alpha_setup.py --writeControl timeStep --writeInterval 1`.
- **Logs of this session:** `g5_fd_u.log`, `g5_fd_kcheck.log`,
  `g5_u_defect.log`, `g5_linearity{,2,3}.log`, `g5_pc_ad_side.log`,
  `g5_sigma.log`, `g5_shell_consistency2.log`, `g5_block_matrix.log`,
  `g5_control.log`, `g5_analysis.log`.
- **Do NOT retry:** ILU/LU on the PC matrices (exit 137); the full
  78,960-cell ADR sweep (~20 GB vs 7.75 GiB); `adjEqnSolMethod="fixedPoint"`
  for the real sweep (must be `"Krylov"`); `getDeltaT`/`getEndTime` under AD
  (`DASolvers.H:344,451,462`).

## 7. Sequencing to G5 → G6

1. Fix (a) + audit (b); rebuild; **re-run G2 bitwise**.
2. Verify: `tmp_linearity.py` additivity ~1e-16, `tmp_sigma_test.py`
   shell converging with `pc_rdm`/`diag(full_pc)`.
3. Switch `d4_g5_adr_reverse.py` loop (line 245) from `solveAdjointFP`
   (base fatal `DASolver.C:3711`) to the Krylov solve with
   `adjEqnSolMethod="Krylov"`, per-step PC refresh, safe tape ordering.
4. Run the 100-step coarse ADR sweep, verify ADR primal J parity, produce
   dJ/dα, feed into `d4_g5_analysis.py` → full gate table → **G5 verdict
   under the D-c rule** (state which rule satisfied).
5. **G6:** record G1–G5 evidence in the runbook, flip the prompt-pack
   ADR/ADF bullet and the audit non-claim line to verified.
6. **Report on D-a:** `calcPCMatWithFvMatrix` = harmful negative result;
   revise runbook blocker #3 and the `fixedPoint` note; revert fix 2.
7. **Update `work/src/cassandra/dafoam_env_doc/texdir_doc/contrailfoam_dafoam_math.tex`**
   (467 lines) with the C++ changes and the theoretical model — user
   directive, do it once the C++ side settles.

---

## Old-time derived-field reconstruction diagnostic and repair (2026-10-20)

**Status: implemented, built, locally validated (G2/T1/T2/T3 PASS).
No ADR-support claim. G5 not passed (AD side still blocked by the
shell-Krylov stall, unchanged by this repair). G6 pending. Level-2/BDF2
unsupported. Long-horizon adjoint NOT yet reclassified as stable
(T5 short-window sweep pending).**

- **Pre-fix evidence (2026-10-19, probe_stageA):** T-group of
  `(dR/dWold)^T·ones` nz=0/5593 (l2=0) at n=15,12,11,8,7; old-T FD
  exactly 0.0; controls old-p FD=7.2660408167e+12 and current-T
  FD=3.6485756684e+13 nonzero.
- **Root cause:** derived old-time `rho`, `he`, `psi`, and `K` (plus
  reconstructed `N2`) were not reconstructed from registered old-time
  independent states — first-access `storeOldTimes` shift-copies made
  them tape-inactive constants.
- **Scope:** level-1 Euler old-time reconstruction only; no
  `storeOldTime`, `setTime`, `thermo.correct`, driver, tolerance, or
  physics-model change. Changed files: `DAResidual.H/.C`,
  `DAResidualContrailFoam.H/.C`, `DASolver.C`, `DADynamicKEqn.C`
  (uncommitted; commit only on explicit request).
- **Validation (2026-10-20):** G2 PASS (max_abs_diff=0, 0/950516);
  T1 PASS (T-group nz=5593/5593 at all n; n=11 norm2 7.774e6→4.014e10);
  T2 PASS (oldT FD 0→−3.6485e13; |AD−FD|/|FD|=1.006e-6 ≤ 1e-4;
  curT control unchanged; **old-p control changed 7.27e12→1.83e13 —
  expected**, new p_old pathways); T3 PASS (bitwise invariance across
  one `calcdRdWOldTPsiAD(1)`; no reconstruction leak on the unhooked
  residual path). Logs: `work/logs/g2_compare.log`,
  `work/logs/stageA/{opsgrp,opsfd,opsdir,t3_invariance}_postfix.log`.
- **Pre-existing artifact (not a repair defect):** a first
  `read_states` at a fresh `setTime` leaves `T_old` = T-current (the
  first level-1 assignment is lost for fields without a pre-allocated
  oldTime — only `T` here); a second identical `read_states` loads the
  disk values (`d4_p3_t0bisect.py`, `t0bisect3.log`). AD and FD see
  identical T_old on the production single-read path.
- Full numbers: runbook → "Session 2026-10-20". Next: T5 short-window
  reverse sweep, then the long sweep; G5 verdict under D-c still
  outstanding.
