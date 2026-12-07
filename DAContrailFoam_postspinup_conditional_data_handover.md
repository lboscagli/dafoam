# DAContrailFoam Post-Spin-Up Conditional Study — Data Handover

Status: design handover only. No spin-up, restart, FD, or ADR jobs have been
launched. No solver, case, or source-code changes are authorized by this
document.

## 1. Purpose and scope

This handover defines a proposed validation path for a conditional unsteady
sensitivity from a fixed, statistically developed LES restart:

\[
\left.\frac{dJ_{\mathrm{window}}}{d\alpha_T}\right|_{W(t_s)=W_s}.
\]

The control is an ambient-temperature perturbation applied after selecting
the restart state. The target is not the full-history derivative because it
excludes the dependence of \(W_s\) on \(\alpha_T\). A result must be called a
**conditional finite-window sensitivity**, not an unqualified LES sensitivity
or a full-history sensitivity.

Initial scope:

- PBE/aerosol physics disabled.
- Fixed timestep for every FD/ADR comparison.
- One scalar control, ambient temperature \(\alpha_T\).
- One mean temperature observation at a radial annular region near
  \(z_{\mathrm{mid}}\).
- No filtering, damping, clipping, tolerance relaxation, or physics changes.
- Preserve all historical G5/S4 results and existing dirty work.

The 2026-11-05 MiMo restart note remains the source of truth for the separate
registered H=5 G5/S4 study. It records that five of eight H=5 cells were
complete and does not authorize extra runs or source edits. Its required
Docker status inspection could not be completed in this environment because
the Docker CLI is unavailable. Do not infer whether a reverse process is
active from this handover; do not resume or launch G5/S4 work here.

## 2. Source files reviewed

- `cassandra` case and solver sources, including the available
  `/tmp/stage3/d3_base` case snapshot.
- `dafoam/src/adjoint/DAInput/DAInputPatchVar.C`.
- `dafoam/src/adjoint/DAResidual/DAResidualContrailFoam.C`.
- `dafoam/src/adjoint/DASolver/DAContrailFoam/DAContrailFoam.C` and its
  energy/species equation includes.
- `dafoam/src/adjoint/DAFunction/DAFunction.C`,
  `DAFunctionVariableVolSum.C`, and `DAFunctionPatchMean.C`.
- `dafoam/d4_gate_scripts/d4_g5_adr_reverse.py` as historical API/mechanics
  reference only.
- `DAContrailFoam_phaseD1_mean_objective_design.md` and the existing CASSANDRA
  `fieldAverage` configuration.
- The post-spin-up prompt pack in
  `/tmp/stage3/dacontrailfoam_postspinup_agent_prompts.md`.

The d3_base snapshot's fields identify themselves as OpenFOAM v2512, whereas
the DAFoam integration runbook records a v2506 target. Confirm the production
solver/toolchain and regenerate the case snapshot from the chosen baseline
before any implementation or run.

## 3. P0 — Ambient-temperature control audit

### Findings

In `/tmp/stage3/d3_base/0/T`, the `inlet` patch is `codedFixedValue` named
`TProfile`. Its code sets `ambVal = 208 K`, `jetVal = 322 K`, `rJet = 0.009 m`,
and transition thickness `d = 0.002 m`; the patch temperature is the radial
blend of those values. The `outlet` patch is `inletOutlet` with
`inletValue = 208 K`. These are two ambient-temperature occurrences with
different boundary roles. The current case does not establish whether the
control should change the inlet ambient blend only or also the outlet
backflow value.

The inlet pressure condition is `zeroGradient`; the outlet is
`waveTransmissive` with `fieldInf = 16235.7 Pa`. The thermo model is
`hePsiThermo` / `multiComponentMixture` / `sensibleEnthalpy` / `perfectGas`.
Thus a temperature control should not independently overwrite pressure,
species, or density. The solver's thermodynamic correction derives enthalpy
and mixture properties from \(p,T,Y\), and the post-PIMPLE density update uses
`thermo.rho()`. Preserve the species inputs and the inert-species closure.

`DAInputPatchVar` looks up the named scalar field and supports boundary types
`fixedValue` and `inletOutlet`; it terminates for other patch types. It cannot
currently set the inlet `codedFixedValue` T profile. It could modify the
outlet's `inletOutlet` reference value, but that alone does not implement the
inlet ambient control. A new, explicitly approved parameterization is
therefore required before conditional FD/ADR implementation. The design must
also state whether both ambient occurrences use the same \(\alpha_T\).

### Recommended definition to approve before implementation

Parameterize the inlet profile as
\[
T_{\mathrm{in}}(r;\alpha_T)
= (208+\alpha_T)
+(322-(208+\alpha_T))f_{\mathrm{jet}}(r),
\]
with the jet temperature, jet radius, and transition thickness unchanged.
Explicitly decide whether the outlet backflow `inletValue` also becomes
\(208+\alpha_T\); do not silently change it. Apply the parameter only after
loading the fixed restart, leaving the restart's internal state and all
non-control fields unchanged. The FD and ADR control mechanism must implement
the same discrete boundary update and derivative.

**Gate P0:** no driver implementation until the inlet/outlet scope and a
supported differentiable input mechanism are approved. Do not treat direct
mutation of the coded patch as an ADR-capable input.

## 4. P1 — Spin-up statistics design

The physical spin-up is at least \(0.3\,\mathrm{s}\). A proposed first
stationarity window is the following \(0.3\,\mathrm{s}\), divided into ten
contiguous \(0.03\,\mathrm{s}\) blocks. For the inspected fixed timestep
\(\Delta t=1.25\times10^{-5}\,\mathrm{s}\), this is 2,400 samples per block
and 24,000 samples in the window. Treat these values as a proposal to
pre-register, not as measured convergence.

Sample these five observables every timestep:

1. Outlet area-average \(T\).
2. Outlet mass flow, using the signed sum of `phi` after verifying its
   dimensions and sign against \(\sum_f \rho\,\mathbf{U}\cdot\mathbf{S}_f\).
3. Outlet area-average axial velocity \(U_z\).
4. Outlet area-average `H2O`.
5. Whole-domain volume-average SGS `k`.

The existing case's `fieldAverage1` samples `U`, `T`, `rho`, and `Sw_local`
every timestep but writes at `writeTime`; that alone does not retain the
blockwise scalar series above. The proposed implementation is scalar
`surfaceFieldValue`/`volFieldValue` sampling (or an equivalent standalone
post-processing sampler) every timestep, plus field-average output for
inspection. Record exact function-object syntax against the chosen OpenFOAM
version before use. Confirm `phi` represents mass flux in the production
case.

For observable \(i\), define a nonzero fixed reference scale \(s_i\) before
the production spin-up and use
\[
D_i^{(b)}=
\frac{|\bar q_i^{(b)}-\bar q_i^{(b-1)}|}
{\max(|\bar q_i^{(b-1)}|,s_i)}.
\]
Proposed floors are \(s_T=208\,\mathrm{K}\),
\(s_{U_z}=1\,\mathrm{m\,s^{-1}}\), \(s_{\mathrm{H2O}}=10^{-4}\) mass
fraction, and \(s_k=10^{-2}\,\mathrm{m^2\,s^{-2}}\). For mass flow use the
absolute baseline inlet mass flow measured once from the unperturbed initial
condition; reject a zero/non-finite reference. Record the input and measured
value for every scale.

Proposed stationarity gate: across the latest five adjacent block pairs,
require \(D_i^{(b)}\le1\%\) for temperature, mass flow, axial velocity, and
H2O, and \(D_k^{(b)}\le5\%\). Estimate integrated autocorrelation time with
an initial-positive-sequence estimator and require at least 50 effective
samples for each observable in the full \(0.3\,\mathrm{s}\) window. If any
criterion fails, collect another pre-registered \(0.3\,\mathrm{s}\) block and
re-evaluate without changing thresholds. These thresholds are proposed for
user approval before any production spin-up.

Candidate restart states are at completed block boundaries after \(t\ge0.3\)
s. For multiple conditional restarts, space selections by at least five times
the largest accepted integrated autocorrelation time. Record sample series,
block means, drift metrics, autocorrelation estimates, effective sample
counts, reference scales, and the precise time/index for every candidate.

## 5. P2 — Complete-restart and determinism audit

Use the same executable, libraries, mesh, serial/MPI layout, input dictionaries,
fixed \(\Delta t\), and restart state for both continuations. Keep the restart
directory immutable; create independent scratch copies and retain a manifest
with file hashes, time name/index, \(\Delta t\), solver build identity,
dictionary hashes, and function-object state.

The restart inventory must explicitly account for:

- Primary/registered state: `U`, `p`, `T`, `O2`, `CO2`, `H2O`, and face flux
  `phi`.
- Mixture/turbulence data: `N2`, `k`, `nut`, `alphat`, `mu`, and `alpha`.
- Derived thermodynamic/energy fields: `rho`, `he`, `psi`, `K`, and `dpdt`.
- Current boundary values and patch metadata for every field.
- Required old-time state, `timeIndex`, `deltaT`, `controlDict`,
  `fvSchemes`, `fvSolution`, PIMPLE settings, and function-object state.

For every field, record whether the selected case actually reads it, derives
it, or reconstructs it; do not infer field availability solely from the
prompt's field list. The DAContrailFoam creation code reads `U`, creates
thermo-owned `p/T/species`, reads `rho` if present, and builds other fields
through thermo/turbulence/solver initialization. The existing
`DAResidualContrailFoam::reconstructDerivedOldTimeFields(1)` reconstructs
old-time inert composition, `he`, `psi`, `rho`, and `K` from the independent
old-time states, then restores the current species snapshots. It explicitly
rejects old-time levels other than 1. Keep the first study on the verified
Euler, fixed-step path; do not assume higher-order old-time support.

Run two independent short continuations from identical restart copies and
compare, at every step, all listed current fields, relevant boundary values,
objective samples, time metadata, and function-object state. First require
bitwise equality on the fixed serial toolchain. If the chosen execution is
not bitwise deterministic, stop and pre-register per-field norm tolerances
before interpreting any sensitivity; do not choose tolerances after seeing
the differences. Verify old-time values are loaded once, that old-time
reconstruction does not perturb current values, and that the first post-restart
step uses the same old-time state in both copies.

**Gate P2:** do not accept a restart until the two continuations pass all
field, history, metadata, objective, and function-object comparisons.

## 6. P3 — Radial temperature objective design

Use \(z_{\mathrm{mid}}=0.7\,\mathrm{m}\) for the inspected 1.4-m case. The
case has 60 nominal axial cells, so a candidate one-cell slab is
\([0.7-0.01167,\,0.7+0.01167]\) m. A candidate first annulus is
\(0.009\le r<0.018\) m, tied to the inlet jet radius and transition scale.
These are mesh-dependent candidates: enumerate selected cells and total
volume on the production mesh, require a nonempty stable selection, and
pre-register the final bounds before running the objective.

For selected cells \(C_R\), define the instantaneous volume mean and fixed
timestep window mean by
\[
T_R(t_n)=\frac{\sum_{i\in C_R}V_iT_i(t_n)}
{\sum_{i\in C_R}V_i},\qquad
\overline T_R=\frac{1}{N}\sum_{n=1}^{N}T_R(t_n).
\]
Use exactly the same step-end samples in the primal, FD, ADR, and independent
post-processing. A variable timestep would require \(\Delta t_n\)-weighting
and is excluded from the first comparison.

For a synthetic-target test, first compute an independent reference mean and
set \(T_{\mathrm{syn}}\) to that value plus a pre-registered nonzero offset,
so the baseline mismatch gradient is not trivially zero. For data assimilation,
replace that target with the observed radial-bin time mean from a matched
measurement window. In either mismatch case define, for a declared scale
\(T_{\mathrm{scale}}>0\),
\[
J=\frac12\left(\frac{\overline T_R-T_{\mathrm{target}}}
{T_{\mathrm{scale}}}\right)^2.
\]
Also retain \(\overline T_R\) itself as an operator-parity diagnostic.

Existing DAFoam functions support `allCells`, `patchToFace`, and `boxToCell`
sources. `DAFunctionVariableVolSum` supplies volume weighting but a single
box cannot express the exact annular-slab intersection; the existing source
parser does not expose a `cellZone` source. The smallest exact path is a
precomputed geometric cell selection plus a narrowly scoped, explicitly
approved objective/source extension. Do not substitute a bounding box and
call it the annulus. An independent post-processing script should use the
same cell-center membership, cell volumes, and time samples and report the
cell IDs, selected volume, \(\overline T_R\), and \(J\). Compare the DAFoam
operator output against that independent result before derivative work.

## 7. P4 — Conditional central-FD harness design

All cases must begin from the immutable, byte-identical P2 restart. Proposed
layout:

```text
postspinup/<study-id>/
  restart_manifest.json
  objective_definition.json
  fd/
    baseline/
    h_small_minus/
    h_small_plus/
    h_large_minus/
    h_large_plus/
  results/fd_comparison.json
```

Each run gets a full scratch copy (not a shared writable restart), identical
mesh and non-control dictionaries, the same fixed timestep and exact same
number of post-restart steps, and the same objective sample indices. Apply
\(\alpha_T\) only to the documented post-restart boundary control. Before and
after each run, verify hashes of all restart state files and record the
control-dictionary diff; only the declared control value may differ.

For an initial proposed FD pair, use \(h_{\mathrm{small}}=0.1\,\mathrm K\)
and \(h_{\mathrm{large}}=0.2\,\mathrm K\), subject to P0 approval and a
pre-run perturbation-scale review. For each size,
\[
g_{\mathrm{FD}}(h)=\frac{J(\alpha_T+h)-J(\alpha_T-h)}{2h}.
\]
Share a single baseline run only if its restart, inputs, objective samples,
and deterministic replay manifest match all four perturbed runs. Record run
identity, restart hash, \(\alpha_T\), \(h\), fixed timestep, step count,
objective samples, final objective, solver status, and central derivative.
Require finite objectives, all runs reaching the identical end index, exact
restart identity, and FD derivatives from the two step sizes agreeing within
a pre-registered 5% relative difference (with an explicit nonzero
denominator floor). Any failed condition invalidates the comparison; do not
silently omit a run.

No FD harness has been implemented or run.

## 8. P5 — Conditional ADR driver design

Implement a new standalone driver only after P0–P4 pass and implementation
scope is separately authorized. It must load the same fixed restart, apply
the same post-restart control, use the same fixed-step window and objective
definition, and produce a primal/objective trace directly comparable with
the FD harness.

Reuse only reviewed solver interfaces and low-level mechanics:

- `PYDAFOAM` solver construction, the documented input interface, state
  readback, and objective evaluation.
- The unsteady reverse-sweep equation and VJP ordering illustrated in
  `mphys/mphys_dafoam.py` and the historical G5 driver.
- `readStateVars(time, level)`, `getOFFields`, `calcJacTVecProduct`,
  `calcdRdWT`, and `calcdRdWOldTPsiAD`, after confirming their semantics for
  the selected conditional window and restart.
- The old-time snapshot/reconstruction safeguards in
  `DAResidualContrailFoam`; preserve them unchanged.

For each step \(n\), form the objective/state forcing and propagated old-time
term, solve the matching transpose system, and accumulate the input derivative
with a documented sign convention, e.g.
\[
\frac{dJ}{d\alpha_T}
=\sum_n\left[
\left(\frac{\partial F_n}{\partial\alpha_T}\right)^\mathsf T
\;-\;
\left(\frac{\partial R_n}{\partial\alpha_T}\right)^\mathsf T\psi_n
\right],
\]
with the objective time weights included in \(\partial F_n\) and
\(dR_n/dW_{\mathrm{old}}\) propagated according to the actual time scheme.
Do not assume the G5 driver formula or its state setup is automatically valid
for this conditional problem.

The driver must log per step: objective weight/direct forcing, propagated
old-time contribution, adjoint norm, Krylov reason and iterations, true
residual, direct \(dF/d\alpha_T\), residual \(dR/d\alpha_T\), cumulative
gradient, peak/current memory, step/time identity, and primal/objective
parity. Store a machine-readable result plus the full text log; refuse
overwrites and fail explicitly on missing fields, mismatched time indices,
non-finite values, failed linear solves, or restart hash mismatch.

Do not copy historical G5/S4 acceptance logic, candidate λ selection,
regularization, or plateau claims. In particular, the prior G5/S4 tolerances
and thresholds are not conditional-study acceptance criteria. No ADR driver
has been implemented or run.

## 9. Ordered gates and deferred work

1. Approve the P0 ambient-control boundary scope and differentiable input
   mechanism.
2. Approve and pre-register P1's stationarity thresholds, scales, sampling,
   and continuation rule.
3. Implement and pass the restart audit in P2.
4. Approve the exact mesh region, objective, synthetic/observed target, and
   independent parity check in P3.
5. Implement and validate the conditional FD harness in P4.
6. Only after FD validity, separately authorize and smoke-test the new
   conditional ADR driver in P5.
7. Any longer horizon, multiple-restart variability study, regularization,
   or LES-PBE extension requires a later design and explicit approval.

The current approval covers design-only P0–P5 audits, writing this handover,
and updating the post-spin-up prompt pack to point here. It does not authorize
spin-up, FD, ADR, source/case edits, changes to historical files, or commits.
