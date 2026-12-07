# Phase D4 / G5 — Data Handover Runbook (2026-10-07)

> **SESSION STATE MOVED (2026-10-29).** Do not restart from this file's
> §0 paste block (it is the 2026-10-07 state). **Restart from
> `RestartOpenCOde_MiMo_session_30Oct2026.md` §6** — six-step
> adjoint-decision protocol Steps 1–4a recorded, amendments B+C
> applied, B0 amended-rule GATE PASS; Step-4b λ cells: lam1em2 DONE
> (dJ/dalpha=-0.00028861340488430074, full m'=1000, ~5.3 h/cell),
> lam1em4 RUNNING at close 2026-10-29 17:15; remaining lam1em6 →
> lam1em8 → `d4_s4_analysis.py`/λ* → 4c/4d → Step-5 → 4e. Everything
> below is historical, kept for evidence only.

> **Purpose:** self-contained briefing so another agent can be prompted with this
> file alone and continue the work. Everything needed (environment, commands,
> state, evidence, next actions, rules) is below.
> **Gate definitions:** `DAContrailFoam_phaseD4_adr_audit.md` §9 (G1 L181, G2
> L185, G3 L189, G4 L195, **G5 L199 = acceptance**, G6 record).
> **No "ADR support" claim anywhere until G5 passes.**

---

## 0. PASTE THIS TO START ANOTHER AGENT

```
Resume Phase D4 (ADR gates G5 acceptance → G6). Read first, in order:
(1) work/src/dafoam/DAContrailFoam_d4_g5_data_handover.md  (THIS file, 2026-10-07)
(2) work/src/dafoam/DAContrailFoam_session_handover.md     (2026-10-06 end of day)
(3) work/src/dafoam/DAContrailFoam_runbook.md → Phase D4 → "Session 2026-10-06 (later)"
    + the "DECISIONS TAKEN — 2026-10-06" block
(4) work/src/dafoam/DAContrailFoam_phaseD4_adr_audit.md §9 (gate definitions)

State: G1/G2/G3 PASS (G2 bitwise after the 2026-10-07 rebuild:
max_abs_diff=0, 0/950516, norm2=5205369.2529319227, absmax=1400533.6289946034).
G4/G4b DONE. G5 FD side PASS (canonical table work/logs/g5_analysis.log).
G5 AD side NOT evaluable, G6 blocked.

The tape-invalidation landmine was fixed (3 one-liners in DASolver.C) and the
DADynamicKEqn tape path was audited: k-block additivity 4.5697e-12 and
homogeneity exactly 0, so the turbulence tape is clean. The blocker is the
matrix-free shell A = dRdW^T: every shell preconditioner stalls at ~0.9995
while the explicit full_pc control converges to 2.20e-05. This session ruled
out (a) BC/tape function asymmetry, (b) a bad shell diagonal, (c) a too-strict
random-RHS criterion as the *sole* cause, and (d) "just add Jacobi scaling" as
a fix (equilibrating the shell changed nothing; equilibrating the *explicit*
matrix does converge, see work/logs/g5_gmres_scaled.log).

Do, in order:
1. Decide the G5 path: either make the shell Krylov-solveable, or switch the
   adjoint solve to the explicit/other route. No new C++ without explicit user
   sign-off (D-a fix 2/3 still have to be reverted first, that IS approved).
2. Revert D-a fix 2 (calcPCMatWithFvMatrix) and fix 3
   (DADynamicKEqn::getFvMatrixFields), record them as a negative/harmful
   result, rebuild with work/scripts/d4_rebuild_dasolver.sh, then RE-RUN G2
   bitwise parity (mandatory after every rebuild).
3. Then steps 5–8 of RestartOpenCOde_MiMo_session_6Oct2026.md: Krylov sweep on
   the D-b coarse case, feed AD into d4_g5_analysis.py under the D-c rule, G6
   records, update contrailfoam_dafoam_math.tex.

Rules: no bare `python` (use D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python …),
quote every glob for the host zsh inside docker exec, delete
dynamicCode/*SHA1Digest* before every AD run, runs are sequential, --j <= 2,
no ILU/LU on PC matrices (OOM, exit 137), nothing is committed unless asked.
```

---

## 1. Environment

| item | value |
|---|---|
| host | `/Users/lbosc/dafoam-source-docker`, macOS, **zsh → quote every glob** |
| container | `dafoam-dev`, worktree mounted `work → /workspace` |
| resources | 10 cores, **~7.75 GiB cgroup, no swap, no MPI** → rebuild `-j2`, probes sequential, `--j` ≤ 2 |
| cases | container-local `/tmp/stage3/` (≈16 GB). **`docker stop` safe, `docker rm` loses them** |
| logs | host `work/logs/` = container `/workspace/logs` |
| plots | `work/logs/plots/` = `/workspace/logs/plots` |
| git | `work/src/dafoam` at tip `cfb88d5`, **dirty** (see §8) |
| ADR env extras | matplotlib 3.11.1, numpy 2.3.5, petsc4py; **no foamToVTK/postProcess** |

### Command templates

Run a probe (from host):

```sh
docker exec dafoam-dev bash --noprofile --norc -c 'cd /workspace && \
  find /tmp/stage3/probe_coarse/dynamicCode -name "*SHA1Digest*" -delete; \
  D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python scripts/<probe>.py \
    /tmp/stage3/probe_coarse > /workspace/logs/<name>.log 2>&1; \
  echo "EXIT=$?" >> /workspace/logs/<name>.log'
```

Rebuild + mandatory G2:

```sh
work/scripts/d4_rebuild_dasolver.sh          # status → work/logs/d4-rebuild-dasolver-status.txt
# then, from /workspace, with d4_orig_env.sh and d4_adr_env.sh respectively:
./scripts/d4_g2_residual_parity.py /tmp/stage3/d4_g1   # orig mode → g2_residuals_orig.npy
./scripts/d4_g2_residual_parity.py /tmp/stage3/d4_g1   # ADR mode  → g2_residuals_adr.npy
./scripts/d4_g2_compare.py                          # must print "G2: PASS (max elementwise rel 0 <= 1e-10)"
```

Read a log: logs are ~4090 lines of OpenFOAM solver output then `XX:` result
lines — grep for the 2-letter prefix (`KL:`, `SG:`, `AB:`, `SR:`, `CT:`, …).

---

## 2. File map

**Gate scripts** `work/scripts/`
- `d4_{adr,orig}_env.sh`, `d4_rebuild_dasolver.sh`, `d4_alpha_setup.py`
- `d4_g1_adr_init.py` (`patch_adr_union_path`), `d4_g2_{residual_parity,compare}.py`,
  `d4_g3_replay.py`, `d4_g4_run.py`
- `d4_g5_adr_reverse.py` — reverse sweep; `FUNC="meanTOutlet"` L47, options
  L90–155 (`adjEqnSolMethod="fixedPoint"` **L111**), solve call `solveAdjointFP`
  **L271–275**, output L312
- `d4_g5_analysis.py` — gate table; `TOL_G5 = 1e-4` (D-c primary), SNR literal rule

**Probes written this session (2026-10-07)** — all `work/scripts/`, all run on
`/tmp/stage3/probe_coarse`, all `EXIT=0`:

| script | log | question |
|---|---|---|
| `tmp_bc_audit.py` | `g5_bc_audit.log` | is the residual function identical with 1 vs 2 BC blocks (tape vs FD)? |
| `tmp_matvec_diag.py` | `g5_matvec_diag.log` | is the shell diagonal sane and stable? |
| `tmp_fd_u.py` | `g5_fd_u.log` | do AD U/k columns match finite differences? |
| `tmp_additivity_block.py` | `g5_addblock.log` | per-state-block additivity / homogeneity |
| `tmp_sigma_test.py` (extended) | `g5_sigma2.log` | does the shell converge with each PC? |
| `tmp_shell_range.py` | `g5_shell_range.log` | shell vs full_pc per block; dead rows; in-range RHS |
| `tmp_contour.py` | `g5_contour.log` | contour plots: flow field + Jacobian diagonals + dead rows |
| `tmp_ksp_scaled.py` | `g5_ksp_scaled.log` | does Jacobi equilibration fix the shell Krylov solve? |

**Earlier probes still useful:** `tmp_linearity.py` (`g5_linearity.log`),
`tmp_gmres_scaled.py` + `tmp_scale_test.py` (`g5_gmres_scaled{,2}.log`,
`g5_scale_test{,2}.log`), `tmp_ksp_realrhs.py` (`g5_ksp_realrhs.log`),
`tmp_ksp_probe.py`, `tmp_matvec_elemwise.py`, `tmp_pc_quality_*.log`.

**Case `/tmp/stage3/probe_coarse`** (D-b coarse mesh, 9,870 cells, 100 steps,
deltaT 1.25e-5, endTime 0.00125): cached
`full_pc.bin` (nnz 28,395,843), `pc_rdm.bin`, `pc_rdm_fvm.bin`,
`dRdWColoring_1.bin`, `b_real_dfdw.npy` (‖b‖₂ = 8.342901e-04),
`sol_real_nofvm.npy`. Mesh is ASCII `constant/polyMesh` (10,664 points,
30,359 faces, 28,861 internal, 3 patches, **non-planar**, z ∈ [0.02333, 1.322]).

**State layout** (`nLocalAdjointStates = 119189`, N = 9,870):
U `[0,29610)` cell-major 3-comp, p `[29610,39480)`, T `[39480,49350)`,
O2 `[49350,59220)`, CO2 `[59220,69090)`, H2O `[69090,78960)`, model k
`[78960,88830)`, phi `[88830,119189)`. `jk = 78960 + cell`.

---

## 3. Gate state

| gate | status | evidence |
|---|---|---|
| **G1** ADR compile + init + 100-step primal | **PASS** | `logs/g1_gate_official.log` |
| **G2** residual parity orig vs ADR | **PASS (re-run after 2026-10-07 rebuild)** `max_abs_diff=0`, `0/950516`, norm2 `5205369.2529319227`, absmax `1400533.6289946034` | `logs/g2_compare.log` |
| **G3** checkpoint/replay | **PASS** rel 3.35e-16 | `logs/g3_replay.log` |
| **G4 / G4b** derivative plumbing + non-smooth instrumentation | **DONE**, zero C++ for G4 | runbook, `logs/g5_g4b.log` |
| **G5** acceptance | **FD side PASS**, **AD side not evaluable** | `logs/g5_analysis.log` |
| **G6** record | blocked on G5 | — |

**G5 FD numbers:** `J0 = 208.015822339389359` (full mesh);
`dJ/dα = 1.744280e-02 / 1.743923e-02 / 1.743741e-02` at h = 0.005/0.01/0.02;
R1–R4, G7, step-size consistency PASS; **D3 SNR FAIL at every h**
(σ_J 7.317205e-03 K vs threshold 5.174046e-02 K, N_eff 2.9) — reported FAIL,
never dropped.

**G5 criteria (criterion 3 from the restart prompt) — both currently FAIL:**
- 3(a) `tmp_linearity.py` additivity `1.435003e-05` → target **~1e-16** — *unchanged by the landmine fix*.
- 3(b) `tmp_sigma_test.py` shell converging with `pc_rdm`/`diag(full_pc)` → *every shell combo stalls at ~0.9995*; only the explicit control converges.

**Cost function (not implicated):** `meanTOutlet`, DAFOAM `function` option
(`patchMean`/`outlet`/`T` index 0/`scale 1.0`/`timeOp average`/`nStepsFrac 1.0`).
ADR coarse J = 208.0000000000024 (`getTimeOpFuncVal`). `getdFScaling`
(`DASolver.C:523`) is the time-op window weight; J enters the solve only via
the real RHS `dFdW*dFScaling`, whose range test is exactly 0 (§5.6).

---

## 4. What was executed on 2026-10-07

Mapped to the 8 ordered actions of `RestartOpenCOde_MiMo_session_6Oct2026.md`:

| # | action | status |
|---|---|---|
| 1 | tape-invalidation landmine fix + rebuild + G2 | **DONE** — `globalADTape4dRdWTInitialized = 0` in `DASolver::updateOFFields` (L1381), `::updateStateBoundaryConditions` (L2944), `::calcResiduals` (L2971); existing reset L1226, set-to-1 L1468. Rebuild `SUCCEEDED 2026-10-07T07:07:13`, log `d4-rebuild-dasolver-20261007-070616.log`. **G2 re-run bitwise PASS.** |
| 2 | audit `DADynamicKEqn` tape path | **DONE** — turbulence tape exonerated (§5.4) |
| 3 | success criteria 3(a) + 3(b) | **EVALUATED: both FAIL** (§3) |
| 4 | report D-a negative result + revert fix 2/3 | **NOT DONE** (revert is pre-approved) |
| 5 | Krylov driver + coarse ADR sweep | **NOT DONE** (blocked on the shell) |
| 6 | AD value into `d4_g5_analysis.py` under D-c | **NOT DONE** |
| 7 | G6 records | **NOT DONE** |
| 8 | `contrailfoam_dafoam_math.tex` update | **NOT DONE** |

Pre-fix baselines for every probe are preserved as
`work/logs/g5_*_pre_landmine.log`.

---

## 5. Evidence (numbers another agent needs)

### 5.1 The landmine fix changed nothing for criterion 3(a)
`g5_linearity.log` (post-fix, identical to pre-fix):
```
shell additivity   1.435003e-05     shell homog+add  3.843706e-05
shell order        0.000000e+00     full_pc additivity 2.672674e-16
shell vs full_pc   v1 3.4671e-02  v2 1.3121e-02  (v1+v2) 2.8681e-02
shell scale 1e-06  3.144809e-05
```

### 5.2 Residual function is tape/FD identical → asymmetry hypothesis eliminated
`g5_bc_audit.log`: `||r2−r1||_inf = 0.000e+00`, `||r3−r2||_inf = 0.000e+00`
at W0 and at perturbed Wp; per-field Norm2 identical for 1 vs 2 BC blocks
(`||r1||_inf = ||r_2bc||_inf = 1.098124e+01`).

### 5.3 Shell diagonal is correct, deterministic, and write-safe
`g5_matvec_diag.log` — `A_ii` vs forward-FD column, ratio `dA/fd`:
`0.982 … 1.006` for idx 8880/8881/8882/15000/15001/21001/21002; identical
values before and after FD state writes. `||W0|max = 1.630717e+04 @ 29627`.

### 5.4 Per-block additivity → turbulence tape is clean, flow blocks carry the noise
`g5_addblock.log` (`additivity / ‖A v₁‖ / homogeneity`):
```
U    4.2248e-06   ‖Av1‖ 5.0731e+02     homog 0
p    3.8615e-06   ‖Av1‖ 9.0089e+01     homog 0
T    2.6716e-05   ‖Av1‖ 2.2326e+07     homog 0     <- dominant
O2   9.2341e-06   homog 0
CO2  2.1681e-16   homog 0              (residual identically 0)
H2O  2.1768e-16   homog 0              (residual identically 0)
k    4.5697e-12   ‖Av1‖ 9.9960e+05     homog 0     <- DADynamicKEqn clean
phi  2.6170e-07   ‖Av1‖ 1.7347e+02     homog 0
ALL  8.0756e-06
```
⇒ homogeneous-but-non-additive map; noise sits in the flow residual blocks (T
worst in absolute terms), **not** in the k/phi/species tape paths.

### 5.5 Sigma test: only the explicit control converges
`g5_sigma2.log` (120 its, UNPRECONDITIONED norm, ASM+ILU(2)):
```
shell    + none            trueRel 9.9947e-01   σmin 3.6199e-01  cond 1.79e+05
full_pc  + none            trueRel 9.9187e-01
full_pc  + diag(full_pc)   trueRel 2.2035e-05   <- control PASSES
full_pc  + pc_rdm          trueRel 1.6634e-05   <- control PASSES
shell    + diag(full_pc)   trueRel 9.9953e-01
shell    + full_pc         trueRel 9.9947e-01
shell    + pc_rdm          trueRel 9.9967e-01
```
`reason=-3` (maxIters) everywhere. **σmin 0.362 ⇒ the shell is not singular.**

### 5.6 Shell vs explicit per block, dead rows, RHS range
`g5_shell_range.log`:
```
block   ‖A v‖        ‖F v‖        ‖A v − F v‖   exact0
U       2.5737e+06   2.3664e+04   2.5738e+06    4428   <- 109× disagreement
p       2.1237e+03   2.1367e+03   2.3619e+02        0
T       3.3202e+05   3.3202e+05   3.3493e+01       0
O2/CO2/H2O/k/phi      agree to <= 0.6%             0
exactly-dead rows over 3 random vectors: 1476 / 119189  (range [795,29597], block U)
shell random b     its=120 reason=-3 trueRel 9.9981e-01
shell in-range b=A·v0 its=120 reason=-3 trueRel 6.5200e-03
```
`g5_ksp_scaled.log` (200 its, same protocol, floors = ‖b on unreachable rows‖/‖b‖,
mask built from **U-column probes only ⇒ a superset of the 1476 dead rows**):
```
floor random     1.875126e-01     floor A*v0  3.615736e-06     floor real dFdW  0.000000e+00
raw    +pc_rdm   random 1.0153e+00   A*v0 3.3740e-03   real dFdW 6.8540e-01
scale  +pc_rdm   random 4.8356e+02   A*v0 8.6780e-03   real dFdW 9.9883e-01
scale  +diag     random 2.1710e+03   A*v0 7.0418e-03   real dFdW 9.9653e-01
```
⇒ **(i)** a random RHS is provably unsolvable (floor 0.19), so the random-RHS
acceptance target `≤1e-6` can never be met — the criterion must be judged on an
in-range or real RHS; **(ii)** the **real adjoint RHS has floor exactly 0** (it
is in range) and still fails raw (0.685 after 200 its); **(iii)** **Jacobi
equilibration of the shell does not help** (it made things worse). Row/col
scales used: `dr p = 6.954e+02`, `dr T = 4.351e+00`, row norms p 4.385e-01 vs
T 7.009e+01, col norms p 3.835e-02 vs T 1.697e+05.

### 5.7 Contour plots + FD validation of the assembled Jacobian
`g5_contour.log`, PNGs in `work/logs/plots/{fig_flow,fig_jac,fig_dead}.png`:
- **`full_pc` diagonal == forward-difference truth**: T med_rel 9.936e-07
  (max 1.037e-06), p 1.470e-06 (max 8.477e-05), Ux 0.0 / 6.015e-10; median
  ratio `pc/fd = 1.0000` for all three ⇒ the assembled Jacobian's diagonal is
  exact and safe to use as a field (FD costs ≈0.3 s/cell ⇒ full-field FD is
  ~50 min/state, hence the PC diagonal).
- **Diagonal magnitudes:** T `5.54e+01 … 4.99e+03` (med 6.60e+02);
  p `4.05e-06 … 2.08e-04` (med 3.06e-05); Ux `4.92e-02 … 4.98e+03`
  (med 6.83e-01). **T vs p row scale ≈ 10⁷** — the saddle-point scaling spread
  is real and huge; `dR_T/dT` and `dR_p/dp` have the same spatial pattern
  (geometry-driven), U is flat except the fine-mesh core.
- **Flow:** |U| med 1 max 50.14; T med 208 K (±0.07 K variation in the slab);
  p med 16235.7; k med 1.48e-4. Mesh is non-planar → plots use a 10% z-slab
  (3,221 of 9,870 cells).
- **Dead U rows: 1476 = 492 cells × 3 components**, scattered through the
  fine-mesh core, co-located with U-row magnitudes down to 1e-288 (a continuum
  from dead to astronomically small).

### 5.8 AD vs FD columns
`g5_fd_u.log`: **U rows match** AD/FD/ref to 0–2.4%. **k rows disagree** —
cell 7000 comp 2: AD `+6.115621e-02`, ref FD `−1.434184e-02` (sign flip);
cell 5000 comp 1: AD 2.35e-4, ref 2.87e-3. `FDmat` (colored `full_pc`) column
is contaminated (identical `−1.629143e-03` across comps of cell 2960) — do not
use `full_pc` columns as a per-state arbiter, only its **diagonal** (validated
in §5.7).

### 5.9 Prior explicit-matrix scaling result (still true, but not transferable)
`g5_gmres_scaled.log` / `g5_gmres_scaled2.log` on the **explicit** operator:
`row+colA` and `blockRowColA` converge in **7–12 its** to trueRel ~1e-7; raw
explicit in ~107 its. This is the basis of the "just add scaling" hypothesis —
§5.6 shows it does **not** transfer to the matrix-free shell.

---

## 6. Diagnosis status (ruled in / ruled out)

**Ruled out:**
1. Tape invalidation (landmine) — fixed; additivity and sigma unchanged.
2. BC/tape function asymmetry — bitwise idempotent (§5.2).
3. Bad/unstable shell diagonal — matches FD to ~0.5% (§5.3).
4. `DADynamicKEqn` tape path — k additivity 4.6e-12, homogeneity 0 (§5.4).
5. Singular shell — σmin 0.362 (§5.5).
6. J / `meanTOutlet` / `getdFScaling` — real RHS floor exactly 0 (§5.6).
7. "Random-RHS stall ⇒ operator broken" — a random RHS is unsolvable by
   construction (floor 0.19); that test cannot pass for any operator.

**Still open (the actual blocker):**
1. The shell diverges/stalls for **every** PC and for the **real** RHS (0.685
   after 200 its), while the explicit truncated `full_pc` converges.
2. The U block is where shell and explicit disagree by **109×** (§5.6) and
   where the 1476 dead rows live.
3. Additivity `1.435e-05` in the flow blocks (target ~1e-16) — may be
   legitimate AD round-off amplified by the 10⁷ T/p scale spread, or a real
   defect; not yet separated.
4. `∂kRes/∂U` column: AD still disagrees with FD (§5.8) while the k-block
   algebra is clean — unresolved.

**Working hypotheses to test next (cheapest first):**
- H1: the U-block disagreement is a **connectivity truncation** difference
  (`maxResConLv4JacPCMat`: URes 2, pRes 2, phiRes 1 …) ⇒ compare shell vs
  explicit restricted to the truncated stencil (script exists:
  `tmp_matvec_elemwise.py`, `tmp_dump_blocks.py`).
- H2: the exact shell needs a **different PC**, not scaling — e.g. the
  AD-compatible PC built on the `full_pc` sparsity but recomputed from the shell
  rows (option 2 of the 2026-10-06 campaign already tried 4 variants, all fail).
- H3: the flow-block non-additivity is a **differential round-off** artifact of
  the 10⁷ scale spread ⇒ test additivity with per-block RHS normalization
  (cheap, `tmp_additivity_block.py` already has the harness).

---

## 7. Ordered next actions

1. **Revert D-a fix 2/3 (pre-approved, no sign-off needed).** Remove
   `calcPCMatWithFvMatrix` use in `DAResidualContrailFoam.C` and the
   `DADynamicKEqn::getFvMatrixFields` port (`DADynamicKEqn.{H,C}`), record
   both as a negative/harmful result in `DAContrailFoam_runbook.md`, rebuild,
   **re-run G2 bitwise** (must stay `max_abs_diff=0`).
   *Acceptance:* `g2_compare.log` prints `G2: PASS (max elementwise rel 0 <= 1e-10)` and the runbook has the negative-result entry.
2. **Settle criterion 3(b) as written:** either make
   `tmp_sigma_test.py` show a shell combo converging, or (recommended, and the
   only route the evidence supports) document that the *random-RHS* form of
   3(b) is unsatisfiable and re-state it on an in-range / real RHS, then judge
   the real-RHS solve (`g5_ksp_scaled.log` baseline: raw 6.8540e-01 @200 its).
   *Acceptance:* a written criterion + a log line meeting it.
3. **Pick and execute the G5 solve route.** Candidates in preference order:
   (a) fix the U block so the shell matches the explicit stencil; (b) use an
   explicit/AD-hybrid operator inside `solveLinearEqn` with `adjEqnSolMethod="Krylov"`;
   (c) accept the fixed-point path (`solveAdjointFP`) if its output can be
   validated. Switch point: `d4_g5_adr_reverse.py` L111 + L271–275.
   *Acceptance:* a converged ψ and a finite `dJ/dα`.
4. **Run the D-b coarse sweep** (9,870 cells; never the 78,960-cell mesh,
   ~20 GB vs 7.75 GiB) and **verify ADR primal J parity first**
   (ADR coarse J = 208.0000000000024).
5. **Feed AD into `d4_g5_analysis.py --logdir /workspace/logs`** and report
   under D-c: primary `≤1e-4` vs h=0.005, secondary clip-relaxed `≤1e-3`
   printed alongside and labelled resource/noise-qualified; SNR literal FAIL
   stays FAIL. *Acceptance:* the verdict line names the rule it satisfied —
   never a bare "G5 PASS".
6. **G6 record** in `DAContrailFoam_runbook.md`; only then may "ADR support"
   be claimed (flip prompt-pack ADR bullet and audit non-claim line 7).
7. **Update** `work/src/cassandra/dafoam_env_doc/texdir_doc/contrailfoam_dafoam_math.tex`
   (467 lines) with the C++ changes and the theoretical model.

**Standing user directives:** no new C++ fixes without explicit sign-off; no
comments added to C++ edits; commit only when asked.

---

## 8. Rules and pitfalls

- **No bare `python`** — always `D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python …`
  (or `d4_orig_env.sh` for the original build). Host is zsh: quote globs.
- **Delete `dynamicCode/*SHA1Digest*` before every AD run.**
- **Runs are sequential**; peak RAM 7.75 GB; `--j` ≤ 2; OOM kills are silent.
- **Never retry ILU/LU on the PC matrices** (OOM, exit 137).
- **PC matrices must be created by `calcdRdWT(1, mat)` first** (else SEGV).
- **`Mat.Type.SHELL` + `setPythonContext` SEGVs** → use `Mat.Type.PYTHON`;
  `petsc4py` Python `mult()` signature is `mult(self, mat, x, y)` (the Mat is
  passed first). `Mat.setValues` needs `int32` indices and CSR triples.
- **Set `ksp.setNormType(UNPRECONDITIONED)`** in standalone tests or you get
  false convergence; always print `reason` and the recomputed true relative
  residual (KSP history via `ksp.getConvergenceHistory()` is None without a
  monitor).
- **Tape ordering:** shell matvecs only inside `solveLinearEqn`/the shell mat;
  all generic `calcJacTVecProduct` calls happen **before** the first shell use.
  `solveLinearEqn` resets `globalADTape4dRdWTInitialized = 0` (`DASolver.C:1226`).
- **Do not call `calcPCMatWithFvMatrix` after the fix-2 revert** (base is a fatal stub).
- **Full-field forward differences cost ≈0.3 s/cell** → prefer the `full_pc`
  diagonal (validated, §5.7) or sample.
- **Nothing is committed.** Dirty tree on tip `cfb88d5`:
  `M DAContrailFoam_{phaseD4_adr_audit,runbook,session_handover}.md`,
  `M dafoam_contrailfoam_copilot_prompt_pack.md`,
  `M d4_gate_scripts/d4_g3_replay.py`,
  `M src/adjoint/DASolver/DASolver.C` (landmine fix),
  `M src/adjoint/DAResidual/DAResidualContrailFoam.C` (D-a fix 1),
  `M src/adjoint/DAModel/DATurbulenceModel/DADynamicKEqn.{C,H}` (D-a fix 3),
  `?? d4_gate_scripts/d4_{alpha_setup,g4_run,g5_adr_reverse,g5_analysis}.py`.

---

## 9. Evidence index

| claim | file |
|---|---|
| rebuild status | `work/logs/d4-rebuild-dasolver-status.txt`, `d4-rebuild-dasolver-20261007-070616.log` |
| G2 bitwise | `work/logs/g2_compare.log` |
| criterion 3(a) baseline | `work/logs/g5_linearity.log`, `g5_*_pre_landmine.log` |
| BC/tape idempotence | `work/logs/g5_bc_audit.log` |
| shell diagonal vs FD | `work/logs/g5_matvec_diag.log` |
| per-block additivity | `work/logs/g5_addblock.log` |
| sigma test (PC matrix) | `work/logs/g5_sigma2.log` |
| block range + dead rows | `work/logs/g5_shell_range.log` |
| scaling on shell + RHS floors | `work/logs/g5_ksp_scaled.log` |
| scaling on explicit matrix | `work/logs/g5_gmres_scaled{,2}.log`, `g5_scale_test{,2}.log` |
| contour plots + FD validation | `work/logs/g5_contour.log`, `work/logs/plots/*.png` |
| AD vs FD columns | `work/logs/g5_fd_u.log` |
| real-RHS KSP baseline | `work/logs/g5_ksp_realrhs.log` |
| G5 FD gate table | `work/logs/g5_analysis.log` |

## 10. Addendum — 2026-10-08 (chunked sweep; supersedes the single-shot sweep plan)

Full state, commands and evidence: **`RestartOpenCOde_MiMo_session_13Oct2026.md`**
(the 8Oct file was superseded and deleted on 2026-10-09; the 9Oct and 12Oct
files were superseded and deleted on 2026-10-12; their states are folded into
§2 of the successors).
Prompts: `dacontrailfoam_agent_prompt_sequence_13Oct2026.md` (C2* → R6).

- R1 smoke PASS; R3 coarse FD set complete (all J=208 exactly ⇒ FD dJ/dalpha = 0.0
  at every h; D3 SNR literal FAIL); R5 gate-script diff applied and synced
  (`--ad-rev`, `--t1`, D-c secondary verdict block).
- R4 single-shot sweep **aborted at 19/100** by user decision (local RAM/CPU);
  `EXIT=143` in `logs/g5_rev_krylov.log`; no gate file; steps unrecoverable.
- `d4_g5_adr_reverse.py` gained a sign-off-approved checkpoint/resume feature:
  `D4_G5_CHUNK` / `D4_G5_RESUME` / `D4_G5_CKPT` / `D4_G5_OUT`. Defaults reproduce
  the old behaviour. Gate file `g5_adr_reverse.txt` and the single
  `REV: dJ/dalpha=` line are written only by the completing run; chunks append to
  **one** log (`g5_rev_krylov_chunked.log`) so R6's first-match regex is safe.
- Validation case `probe_ckpt_val` (2-step window of the coarse case; its root
  must contain `dRdWColoring_1.bin` + `.info` or `calcdRdWT` aborts at
  `DAColoring.C:1021`). REF run PASS: `dJ/dalpha=-2.1281728087727861e-14`,
  `EXIT=0`; C1/C2 (chunk-stop then resume) must match REF bitwise before the
  campaign starts — see handover §4.
- Campaign: `D4_G5_CHUNK=10` sessions on `/tmp/stage3/probe_coarse`
  (~80 min, ~5.4 GiB each; ~13–14 h total), then R6 with
  `--ad-rev /workspace/logs/g5_rev_krylov_chunked.log --t1 0.00125`.
- Expected honest G5 outcome on this window: FD = 0 exactly ⇒ primary/secondary
  ratio inf ⇒ FAIL under the named rule; SNR literal FAIL. Never a bare
  "G5 PASS".

## 11. Addendum — 2026-10-09 (V1 PASSED; campaign 4/10 chunks)

Full state, commands and evidence: **`RestartOpenCOde_MiMo_session_13Oct2026.md`**
replaces `RestartOpenCOde_MiMo_session_9Oct2026.md` (deleted 2026-10-12).
Prompts: `dacontrailfoam_agent_prompt_sequence_13Oct2026.md` (C2* → R6).

- **V1 PASSED**: C1 chunk-stop (checkpoint written, gate file untouched, zero
  `REV: dJ/dalpha=` lines, `EXIT=0`) + C2 resume (`REV: RESUME from n=1 of 2`,
  gate file rewritten, checkpoint removed, `EXIT=0`); compare printed
  **BITWISE_MATCH** against REF
  `dJ/dalpha=-2.1281728087727861e-14`. Evidence exported to the host at
  `evidence_ckpt_val_9Oct2026/` (container originals `/tmp/ckpt_val_logs/`).
- **Campaign chunks 1–4 of 10 done = 40/100 reverse steps**, all `EXIT=0`,
  `nnz=28395843 states_dmax=0.000e+00` on every assembly, first-step Krylov
  `reason=2` (`its=5/4/5/5`, `trueRel=1.686e-12 / 9.834e-14 / 2.758e-11 /
  4.452e-11`), AD primal `J=208.00000000000026`.
- Checkpoint now `/workspace/logs/g5_adr_reverse.ckpt.npz` with
  `n_next=60 dJ/dalpha_so_far=-1.5563258993148774e-21`
  (md5 `bc5f1ade2f72597b49b1f66541549c0b`); single log
  `/workspace/logs/g5_rev_krylov_chunked.log` (1.14 MB, 4 × `EXIT=0`,
  **zero** `REV: dJ/dalpha=` lines, **no** gate file yet) — R6 `--ad-rev`
  first-match regex still safe.
- Next: Prompt C2 chunks 5–10 (resume, one job at a time), then R6 with
  `--ad-rev /workspace/logs/g5_rev_krylov_chunked.log --t1 0.00125`.
  Expected honest outcome unchanged (see §10 last bullet).

## 12. Addendum — 2026-10-12 (campaign 5/10 chunks = 50/100 steps)

Full state, commands and evidence: **`RestartOpenCOde_MiMo_session_13Oct2026.md`**
replaces `RestartOpenCOde_MiMo_session_9Oct2026.md` (deleted).
Prompts: `dacontrailfoam_agent_prompt_sequence_13Oct2026.md` (C2* → R6).

- **Campaign chunk 5 of 10 done = 50/100 reverse steps**, `EXIT=0`,
  `nnz=28395843 states_dmax=0.000e+00` on every assembly, first-step Krylov
  `step=60 reason=2 its=6 trueRel=1.634e-12 rss=5520MB`, AD primal
  `J=208.00000000000026`. RESUME total bitwise-equal to chunk 4 PARTIAL
  (`-1.5563258993148774e-21`).
- Checkpoint now `/workspace/logs/g5_adr_reverse.ckpt.npz` with
  `n_next=50 dJ/dalpha_so_far=-3.8903922134259427e-16`
  (md5 `2ad5e7a3150055b111236c7b68f26ca5`); single log
  `/workspace/logs/g5_rev_krylov_chunked.log` (5 × `EXIT=0`, 50 assemblies,
  **zero** `REV: dJ/dalpha=` lines, **no** gate file yet) — R6 `--ad-rev`
  first-match regex still safe.
- Next: Prompt C2 chunks 6–10 (resume, one job at a time; chunk 6 prints
  `REV: step 50/100`), then R6 with
  `--ad-rev /workspace/logs/g5_rev_krylov_chunked.log --t1 0.00125`.
  Expected honest outcome unchanged (see §10 last bullet).
- **PAUSED (user decision 2026-10-12) at 5/10 chunks.** Rationale: the binary
  G5 verdict is sealed on this window (FD=0 exactly ⇒ ratio inf; SNR literal
  FAIL) — chunks 6–10 add no decision-relevant information, only the final AD
  digits and the complete Krylov/stability record. Checkpoint preserved
  (`n_next=50`, md5 `2ad5e7a3150055b111236c7b68f26ca5`); campaign + R6 resume
  only on explicit user request. R6 against the incomplete log would FATAL
  (`d4_g5_analysis.py:96–99`, no gated `REV: dJ/dalpha=`). Live work: R8
  (math document) and Part II (primal parity).

## 13. Addendum — 2026-10-20 (old-time reconstruction repair — locally validated)

**Status: implemented, built, locally validated (G2/T1/T2/T3 PASS).
No ADR-support claim. G5 verdict still unchanged: FD side PASS, AD side
not evaluable under the old dead-T pathway — the repair removes that
blocker but the shell-Krylov stall (§6) remains; G5/G6 pending.**

- The Stage-A reverse-sweep root cause (dead T old-time pathway, n=11
  sign flip) was diagnosed as missing reconstruction of derived
  old-time `rho/he/psi/K` (+ `N2` closure) and **repaired**
  (level-1 Euler only; 4 source files: `DAResidual.H/.C`,
  `DAResidualContrailFoam.H/.C`, `DASolver.C`, `DADynamicKEqn.C`;
  rebuild `libDASolverADR.so` 2026-10-19 15:45). Design and pre-fix
  numbers: runbook → Sessions 2026-10-19/2026-10-20.
- Validation 2026-10-20 (probe_stageA, step 11): G2 parity PASS
  (max_abs_diff=0); T-group of `(dR/dWold)^T·ones` nz=0→5593/5593 at
  n=15,12,11,8,7; oldT FD 0.0→−3.6485e13 with AD-vs-FD rel 1.006e-6;
  T3 invariance bitwise PASS across one `calcdRdWOldTPsiAD(1)`.
- Note for G5 replays: a first `read_states` leaves `T_old` = T-current
  (pre-existing `readStateVars` first-touch artifact); a second
  identical `read_states` loads disk. Single-read = production path;
  AD and FD agree on it.
- Next for G5 (unchanged order): decide shell-Krylov path or explicit
  route; revert D-a fix 2/3; re-run G2 after any rebuild; Krylov sweep
  under the D-c rule. This addendum does NOT reclassify G5 or the
  long-horizon adjoint as stable.

## 14. Addendum — 2026-10-21 (frozen-closure stationary mean branch — PROPOSED design, reconstructed)

**Status: proposed (design only, zero code). This is Step-6 branch B of the
six-step adjoint-decision protocol, not a parallel verdict. No ADR-support
claim; G5/G6 pending; nothing committed.**

- **Provenance / caveat:** the design was delivered in chat only on
  2026-10-20 and is *reconstructed* 2026-10-21 from
  `RestartOpenCOde_MiMo_session_21Oct2026.md` §4a (original chat text
  unrecoverable). Full note:
  `work/src/dafoam/DAContrailFoam_frozen_closure_mean_design.md`.
  **All numeric gates in it are re-proposed and require user confirmation
  before they are treated as pre-registered.**
- **Why:** the reverse dual amplifies beyond a clean ~6–7-step window and
  Fix #1 + Fix #2 did not cure it (T5 NOT PASS, 2026-10-20), so this branch
  changes the *problem*: solve a stationary compressible Favre system with
  every unclosed term frozen from a base run, instead of marching a dual.
- **Design in one line:** stationary continuity/momentum/enthalpy/species
  (+ stationary SGS-k) with `R̄_ij`, `q̄_j`, `F_kj` and the SGS flux fields
  (`k`, `ε_sgs`, `ε_tot`, `cellLength`, `τ_eddy`, … — the
  `turbulenceScales_dynamicKEqn` output list) held constant and registered
  AD-passive; control = `alphaJet`; objective = `meanTOutlet` (no `timeOp`)
  + `(λ/2)‖α−α_ref‖²`; new solver family **`DAContrailFoamMean`**.
- **Reuse:** mesh/thermo/species, `DAFunction` + `meanTOutlet` dictionary,
  `inputInfo`, route-B Krylov pattern (as a NEW script), gate conventions,
  union env. **No reuse:** `d4_g5_adr_reverse.py`, `timeOp`/`getdFScaling`,
  old-time reconstruction and both fixes, T5 checkpoints — a steady solver
  has no time index, i.e. it dodges the entire defect surface repaired on
  2026-10-19/20.
- **Ladder A–E / milestones M0–M3:** A steady-primal convergence; B frozen
  injection fidelity; C gradient verification (FD 25% rule + `|AD−FD|/|FD|
  ≤ 1e-4`); D λ-decade stability (≤5% spread); E surrogate fidelity vs the
  unsteady truth *including the sign/magnitude of `dJ/dα` against the
  protocol Step-1 FD anchor*. M0 = standalone **stats extractor, no DAFoam
  code** (= "Prompt D fallback" of the 21Oct restart, runs in parallel with
  the protocol); M1 stationary primal; M2 stationary AD; M3 regularised loop.
- **Limitations binding any claim:** frozen-closure bias
  (`∂closure/∂α ≡ 0`, frozen-turbulence class); steady-solution-of-mean ≠
  mean-of-unsteady; stationarity may simply fail for the jet (a result, not
  a bug to relax tolerances over); mean objective only, no PBE/aerosol.
- Relation to §13: unchanged — none of this reclassifies G5, G6 or the
  long-horizon adjoint; it is the *fallback* if protocol Step 5 finds no
  plateau (Step 6 branch B; branch A is NILSS/NILSAS).
