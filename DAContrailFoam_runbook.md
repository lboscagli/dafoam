# DAFoam contrailFoam integration runbook

## Objective

Implement the smallest correct first DAFoam integration for the reduced CASSANDRA multicomponent gas-phase solver, with aerosol and PBE physics disabled.

This path intentionally targets the no-PBE configuration:

- aerosolActive false;
- massCouplingActive false;
- heatCouplingActive false;

The goal is to support the gas-phase transient compressible multicomponent solver while deferring the full aerosol/PBE and dynamic-LES turbulence work.

## Working assumptions

- CASSANDRA standalone solver: contrailFoam
- DAFoam fork: feature/contrailfoam-primal-wrapper
- OpenFOAM: v2506
- DAFoam baseline already validated in original, ADR, and ADF modes
- The reduced solver must preserve the compressible PIMPLE structure from DARhoPimpleFoam
- The species transport pattern comes from the standalone contrailFoam equations
- dynamicKEqn in the DAFoam turbulence adjoint layer is not yet supported and remains out of scope for this phase

## Scope boundaries

This implementation intentionally does not include:

- aerosol moment transport
- PBE / microphysics / source coupling
- latent vapor sink or latent heat source terms
- dynamicKEqn turbulence adjoint suppor
- incomplete DAContrailFoam stub registration without DAStateInfo and DAResidual initialization
- modifications to generated lnInclude or Make/linux* directories

## What is logically needed for this first correct implementation

The first implementation should be built around the minimum set of solver and model features needed to reproduce the standalone no-PBE gas-phase dynamics in DAFoam.

### 1. A proper compressible PIMPLE solver family

- A new DAFoam runtime-selectable solver family is required because the existing compressible solvers do not encode the CASSANDRA multicomponent gas-phase structure.
- The solver must follow the transient compressible PIMPLE workflow used by `DARhoPimpleFoam` rather than copying a constant-property simplification.
- The real OpenFOAM references are the compressible pressure-based solver family (`rhoPimpleFoam` / `rhoSimpleFoam`) and the CASSANDRA `contrailFoam` implementation.

### 2. Thermodynamic model compatibility

- The reduced solver must work with `psiReactionThermo` and `multiComponentMixture`.
- The gas model is not a chemistry-disabled reacting-flow model in the usual sense; it is a multicomponent ideal-gas transport solver with `hePsiThermo` and no net chemical source.
- The required thermodynamic closure is the OpenFOAM mixture-thermo machinery, not ad hoc constant-property reconstruction.

### 3. Species transport states and reconstruction

- Every active non-inert species must be represented as a discrete transported state in the DAFoam residual structure.
- The inert species (`N2`) must be reconstructed from the mass-fraction sum constraint, not treated as a separate transported field in the first pass.
- The residual pattern should match the standalone `YEqn_aero.H` form:
  - transient term
  - conservative convection term
  - diffusive term using `muEff/Sc`
  - zero source term in the reduced no-PBE path

### 4. Enthalpy and pressure-correction coupling

- The sensible-enthalpy equation must include the same pressure-work and kinetic-energy terms used in the standalone solver.
- The pressure correction and face-flux update must occur through the same PIMPLE structure used in the compressible pressure-based OpenFOAM solver.
- The first pass should not include aerosol-derived latent source terms or microphysics coupling.

### 5. Turbulence-model scope discipline

- DAFoam has no current support for `dynamicKEqn` in the turbulence adjoint layer.
- For the first correct implementation, the turbulence model used by the primal must be one already represented by DAFoam, or the case must be restricted to a supported model.
- This is a scope guard, not a physics limitation of the standalone solver.

### 6. Derivative and validation discipline

- The initial implementation should focus on primal consistency and residual structure.
- Only after the reduced gas-phase state is converged should the adjoint derivative path be validated.
- In the future, the full PBE/aerosol extension will require explicit treatment of positivity and source splitting, because those operations are non-smooth and must be handled carefully for adjoint work.

### 7. Reduced species block boundary

The reduced implementation should solve the active non-inert species equations in the same conservative finite-volume form used by the standalone solver,

- transient term: $\partial_t(\rho Y_k)$
- convection term: $\nabla \cdot (\phi Y_k)$
- diffusion term: $\nabla \cdot (\mu_{\mathrm{eff}}/Sc \nabla Y_k)$
- source term: zero in the no-PBE, no-aerosol stage

The inert species is then reconstructed from the mass-fraction constraint,

$$
Y_{\mathrm{inert}} = 1 - \sum_{k \in \mathcal{A}} Y_k,
$$

where $\mathcal{A}$ is the set of active non-inert species. This is the correct reduced gas-phase boundary for the first DAFoam patch; the latent-vapor and microphysics source terms remain disabled until the full aerosol/PBE model is implemented.

## What DAContrailFoam can do (current capabilities)

DAContrailFoam is a DAFoam runtime-selectable solver family
(`solverName: "DAContrailFoam"`, registered in the `Compressible` registry) that
targets the reduced CASSANDRA contrailFoam gas-phase physics — compressible,
transient, multicomponent, no aerosol/PBE. Verified and structural capabilities
after Stage 1+2:

- **Instantiable end to end in original mode:** `PYDAFOAM` construction with
  `solverName: "DAContrailFoam"` completes: the C++ solver registers, reads the
  case, and initializes every layer (verified by the container smoke test).
- **Full thermodynamics:** `psiReactionThermo` (`hePsiThermo` +
  `multiComponentMixture`), Sutherland transport, ideal-gas closure, inert
  specie `N2` validated at startup; owns and registers `p`, `T`, `thermo:psi`,
  and species fields `O2`, `CO2`, `H2O`, `N2` from the case `0/` directory.
- **Complete primal field set:** `U`, `rho`, `phi`, `dpdt`, `K`, pressure
  control, `MRFProperties` registry entry — i.e. everything standalone
  contrailFoam's `createFields.H` builds, in DAFoam ownership conventions.
- **Turbulence-agnostic selection:** reads `simulationType` from
  `constant/turbulenceProperties` and instantiates either LES (`LESModel`, the
  case's `dynamicKEqn`) or RAS — no RAS-only hard-code — plus the DAFoam
  `DATurbulenceModel` adjoint-side wrapper of the same model.
- **Full adjoint-side object graph:** `createAdjoint.H` runs and its every
  registered-object lookup succeeds (DAModel, DAStateInfo, DAIndex, DAField,
  DAResidualContrailFoam, DACheckMesh, DALinearEqn, objective function list).
- **Defined adjoint state vector:** `U, p, T, O2, CO2, H2O, nut` (per cell) and
  `phi` (per face) — count verified exact against the mesh
  (`9*nCells + nFaces = 8,337,125` on the NASA PAL case).
- **Physically validated transient primal (Stage 3, Phases A–C):**
  `solvePrimal()` runs the full outer time loop with CASSANDRA ordering
  (`readTimeControls` → `storePrevIter` → `CourantNo`/`setDeltaT` → `++runTime`
  → `rhoEqnContrail` → PIMPLE(`UEqn`→`YEqn`→`hEqn`→`pEqn`) → turbulence
  `correct()` → `rho = thermo.rho()` → write), with `reduceIO` intermediate
  writes via `writeAdjStates` and a full `runTime.write()` on the last step.
  `DADynamicKEqn` k-residual dimensions fixed in Phase A so
  `calcPrimalResidualStatistics` passes (`Total Residual Norm2 12447191.93`).
  Field-level validation (Phase C) against standalone contrailFoam: step-1
  gates bit-exact except the documented FP-level k source seed; long-run
  snapshot at t=0.06 agrees on means to ≤3.5% (`UMean`) / ≤1.0% (`TMean`,
  `rhoMean`), inlet patch values bit-identical; outlet-BC investigation found
  no boundary-treatment defect (see Phase C findings below).

In short: discovery, construction, field creation, turbulence selection,
adjoint plumbing, the physics time loop, and primal field validation are
complete in original mode. The remaining work is the Phase D adjoint path:
time-averaged mean-observation objective → ADR enablement audit → ADR/ADF
rebuild (explicitly gated) → finite-difference-validated derivatives.

## Progress so far

### Step 1: solver family skeleton

Created the first minimal DAFoam solver family skeleton for a dedicated DAContrailFoam entry:

- src/adjoint/DASolver/DAContrailFoam/DAContrailFoam.H
- src/adjoint/DASolver/DAContrailFoam/DAContrailFoam.C

This follows the lifecycle of DARhoPimpleFoam and keeps the solver runtime-selectable but intentionally simple.

### Step 2: registration

Updated the DAFoam solver registry and build list so the new solver is discoverable:

- src/adjoint/Make/files
- dafoam/pyDAFoam.py

This is the minimal build-level requirement for the new runtime-selectable solver family.

### Step 3: DAStateInfo registration

Created a dedicated DAStateInfo class:

- src/adjoint/DAStateInfo/DAStateInfoContrailFoam.H
- src/adjoint/DAStateInfo/DAStateInfoContrailFoam.C

It registers the reduced gas-phase state family and preserves the solver metadata expected by DAFoam:

- p
- T
- Y (multicomponent species aggregate state)
- U
- phi
- nut

The key design decision was to do this without pretending to support the full aerosol/PBE system yet.

### Step 4: DAResidual skeleton

Created the corresponding DAResidual class:

- src/adjoint/DAResidual/DAResidualContrailFoam.H
- src/adjoint/DAResidual/DAResidualContrailFoam.C

This class follows the same compressible transient structure as the rhoPimple residual, but the multicomponent species transport is kept to the reduced no-PBE form.

### Step 5: reduced multicomponent species residual path

Extended the residual implementation to include the reduced no-PBE species-transport logic based on the standalone contrailFoam formulation:

- solve active non-inert species mass fractions
- reconstruct the inert species as $1 - \sum Y_k$
- use the effective diffusion form with $\mu_{eff}/Sc$
- omit aerosol/PBE source terms

This matches the physical intent of the reduced solver while still staying within a minimal first implementation.

## Current status

Phases A–C of the validation plan are complete (details in the sections below):

- **Phase A — residual validation: passed.** kResidual dimensions fixed to
  `rhoDimensions()*k_.dimensions()/dimTime` (DADynamicKEqn.C); smoke test and
  `--residuals` both pass.
- **Phase B / Stage 3 — primal parity: passed.** Time loop + equation parity
  committed as `6f7a7ca` "Add Stage 3 primal time loop and contrail equation
  parity" (9 files, +288/−104, incl. `rhoEqnContrail.H`).
- **Phase C — standalone-vs-DAFoam comparison: executed; engineering-level
  pass, formally partial.** Gates + 0.06 s twin runs + figure export done;
  the 0.3 s run was stopped early (t≈0.076) for the outlet-BC investigation,
  which found no BC defect (below). The remaining optional action is the
  end-of-run (0.3 s) and time-averaged-field comparison if a full-length run
  is wanted; Phase D has been authorized to start in parallel.
- **Phase D — D1/D2/D3/D4 documents complete; D2 + Prompt 2 code committed.**
  Commits: `f33eab6` (D2 bounds guard + Phase A–D2 record), `fef5cc5`
  (Prompt 2 fail-fast error handling, verified with five failure-case runs),
  `dc28c07` (status docs). D1 design in
  `DAContrailFoam_phaseD1_mean_objective_design.md`; D2 delivered the
  `functionTimeSteps_` bounds guard (`DASolver.C` `calcAllFunctions` store),
  the `--func` driver option that injects `meanTOutlet`, an original-mode
  rebuild with a clean log, and a 0.012 s validation run against `fieldAverage1`
  (`evalFunctions` 208.0155615012 K vs `TMean` outlet areaAverage
  208.0159243 K — difference −1.74e-6 rel, entirely dt-weighting). D3 plan in
  `DAContrailFoam_phaseD3_sensitivity_plan.md` (inlet jet velocity scale α,
  fixed-dt FD protocol, R1–R4 checks, G1–G7 acceptance, costed run matrix);
  D4 audit in `DAContrailFoam_phaseD4_adr_audit.md` (non-smooth inventory,
  coded-BC blocker, replay/time-average requirements, G1–G6 build/test gates).
  Session state in `DAContrailFoam_session_handover.md`.

## Recommended next step

Phase D per `dafoam_contrailfoam_copilot_prompt_pack.md` (state in
`DAContrailFoam_session_handover.md`, resume prompts in its §3):

1. **D2 + Prompt 2 — done.** Bounds guard + fail-fast error handling
   (`fef5cc5`), rebuilt clean, verified by five failure-case runs (see the
   Phase D2 / Prompt 2 sections); `meanTOutlet` validated vs `fieldAverage1`
   (−1.74e-6 rel, dt-weighting only). Optional D2 follow-ups: a dt-weighted
   `timeOp` if exact `fieldAverage` agreement is wanted; recompute-from-t0 on
   restart before any adjoint use.
2. **D3 — plan done** (`DAContrailFoam_phaseD3_sensitivity_plan.md`).
   Execution is the next *compute* step: pilot run (fixed dt = 1e-5, Co
   check), R1 determinism gate, then the Tier-1 FD matrix (≈ 8.6 h serial),
   report dJ/dα with CI under G1–G7. No solver code required (control = one
   constant in `0/U`).
3. **D4 — audit done** (`DAContrailFoam_phaseD4_adr_audit.md`). The
   ADR/ADF rebuild remains gated on explicit request; when requested, start
   at gate G1 (ADR compile + coded-BC runtime compile) and finish at G5
   (FD validation of the 0.012 s `meanTOutlet` window) before any "ADR
   support" claim.

## Files to watch

- cassandra/applications/solvers/contrailFoam/createFields.H
- cassandra/applications/solvers/contrailFoam/YEqn_aero.H
- cassandra/applications/solvers/contrailFoam/hEqn_aero.H
- dafoam/src/adjoint/DAResidual/DAResidualRhoPimpleFoam.C
- dafoam/src/adjoint/DAStateInfo/DAStateInfoRhoPimpleFoam.C
- dafoam/src/adjoint/DASolver/DARhoPimpleFoam/DARhoPimpleFoam.C

## Step 6 (Stage 1): original-mode compile fixes

Two root compile errors were fixed in the DAContrailFoam translation unit (the rest
of the file's diagnostics were cascade warnings from these):

1. `createRefsContrail.H` — `fv::convectionScheme<scalar>::New(...).ptr()` called
   `tmp<>::ptr()`, which is deleted in OF v2506 (the "clone" cascade in `tmpI.H`).
   Fixed to keep the returned `tmp` directly:

   ```cpp
   tmp<fv::convectionScheme<scalar>> mvConvection =
       fv::convectionScheme<scalar>::New(mesh, fields, phi, mesh.divScheme("div(phi,Yi_h)"));
   ```

   This is the same expression `DAResidualContrailFoam.C` (compiles) and CASSANDRA
   `YEqn_aero.H` use; consumers use `mvConvection->fvmDiv(...)`, which `tmp` supports.

2. `YEqnContrail.H` — `volScalarField sumY("sumY", mesh, dimensionedScalar(...))`
   used a constructor that no longer exists in v2506. Fixed to the CASSANDRA
   `YEqn_aero.H` pattern: `volScalarField sumY(0.0*Y[0]);`.

## Step 7 (Stage 2): initSolver / createFields structural fix

The skeleton's `createFieldsContrail.H` looked up a `psiReactionThermo` that was
never created and re-created `p`/`T`/`phi` in the wrong registry instance. It was
rewritten so every object the residual/adjoint machinery looks up is created and
registered, in the correct order, matching standalone CASSANDRA field creation and
DAFoam ownership conventions (`DARhoPimpleFoam`):

- `createFieldsContrail.H` (rewritten), executed inside `initSolver()`:
  1. `pThermoPtr_.reset(psiReactionThermo::New(mesh))` — creates/registers
     `thermophysicalProperties` and owns `p`, `T`, `thermo:psi`, and the species
     `Y` fields (all `MUST_READ` from the start-time directory);
     `thermo.validate(args.executable(), "h", "e")`;
     inert-specie validation copied from CASSANDRA `createFields.H`
     (`FatalIOErrorIn` if `inertSpecie` not in the species list);
  2. `rho` with `READ_IF_PRESENT`/`AUTO_WRITE` initialized from `thermo.rho()`;
     `U` `MUST_READ`; `phi` via `compressibleCreatePhiPython.H`
     (declares `phi` and sets `phiPtr_`, DAFoam's standard include);
     `mesh.setFluxRequired(p.name())`;
  3. `pressureControlPtr_` constructed with `pimple.dict()` (proven by standalone
     CASSANDRA and DAPimpleFoam);
  4. `compressible::turbulenceModel::New(rho, U, phi, thermo)` — registers `nut`
     (an adjoint state) and `alphat` (a residual lookup), both present in the
     generated `0/` directory;
  5. `dpdt` (dimensions `p/dimTime`) and `K = 0.5*magSqr(U)` — the two derived
     fields `DAResidualContrailFoam` looks up, same as `DARhoPimpleFoam`;
  6. `MRFPtr_.reset(new IOMRFZoneListDF(mesh))` — registers `MRFProperties`
     (reads the dict only if present; the case has none).
- `DAContrailFoam.H` — `pThermoPtr_` changed from raw pointer to
  `autoPtr<psiReactionThermo>` (thermo owns `p`/`T`, so the old `pPtr_`/`TPtr_`
  members were removed to avoid double ownership/double registration); added
  `pressureControlPtr_` and `MRFPtr_`; added `#include "pressureControl.H"`.
- `DAContrailFoam.C::initSolver()` — reordered to the proven DAPimpleFoam shape:
  `args` → `createPimpleControlPython.H` → `createFieldsContrail.H` →
  turbulence model name read from `constant/turbulenceProperties` with an
  **LES-or-RAS branch** (`LES` subdict `LESModel` if present, else `RASModel`;
  no RAS-only hard-code, per the prompt-pack stop condition) →
  `DATurbulenceModel::New(...)` (must precede `DAModel`) → `#include "createAdjoint.H"`
  (previously missing entirely; creates `DAModel`, `DAStateInfo`, `DAIndex`,
  `DAField`, `DAResidual`, `DACheckMesh`, `DALinearEqn`, function list).
- `createRefsContrail.H` — reordered so `thermo` is bound first;
  `volScalarField& p = thermo.p()` (not a dangling `pPtr_`); the unused, null
  `T` dereference removed (`T` only ever used as `thermo.T()`); everything else
  (`rho`, `U`, `phi`, `K`, `dpdt`, `psi`, species, `MRF`, `turbulence`) now
  dereferences pointers created in Step 7.

Consistency argument for each choice: field creation list and inert-specie check
copy standalone CASSANDRA `createFields.H`; pointer ownership, `validate`,
`thermo.rho()`, `dpdt`/`K` construction, pressure control and the initSolver
sequence copy `DARhoPimpleFoam`/`DAPimpleFoam`; equation files were left byte-
identical to their CASSANDRA ports (`UEqnContrail`/`YEqnContrail`/`hEqnContrail`/
`pEqnContrail`).

## Verification performed

1. **Compile (original mode):** detached build via
   `scripts/build_dafoam_source.sh`; log `logs/dafoam-Allmake-20260929-152848.log`
   shows `Ctoo: DAContrailFoam.C`, `link: libDASolver.so`, `Build Successful!`,
   **0 errors**, one expected warning (`unused runTime` in `createRefs`, kept for
   Stage 3's time loop). The log, not `dafoam-Allmake-status.txt`, is the
   authoritative check (the status file can report stale SUCCEEDED).
2. **Runtime smoke test (in the `dafoam-dev` container, not on the host):**
   generated the case `0/` with `generate_inlet_BCs.py`, built the mesh with
   `blockMesh` from the case's existing `system/blockMeshDict`, then ran
   `scripts/smoke_test_dacontrail.py`. The script bypasses ADR/ADF initialization
   (the AD libs are stale: `libDASolverADR.so` predates this patch,
   `libDASolverADF.so` has no `DAContrailFoam`) and runs original mode only.
   Result **PASS**: full `PYDAFOAM` construction (= `initSolver` →
   `createFields` → turbulence/`DATurbulenceModel` → `createAdjoint`, whose every
   registered-object lookup would fatal if a field were missing) succeeded;
   adjoint state count exactly `9*nCells + nFaces = 8,337,125`; `dpdt`, `K`,
   `rho` readable through the public API (`rho=0.2708` consistent with thermo).

## Known remaining items

- **Phase C formal closure (optional):** the 0.3 s twin runs (`da_long`,
  `of_long`) were stopped at t≈0.076 for the outlet-BC investigation; a full
  run + final-field/time-mean comparison can be re-run later if a formal
  Phase C sign-off beyond the current evidence is wanted.
- **`reduceIO` intermediate writes omit `N2`, `nut`, `alphat`, `rho`** (and
  the `uniform/time` state dict); final-step writes are full. Comparison
  scripts must not expect those fields in intermediate time dirs.
- **LES `nut`/`k` pointwise divergence is real and expected:** the dynamic
  Germano model amplifies the FP-level step-1 k source seed
  (`maxRelDiff(nut)=1.88` already at step 3); comparisons need engineering
  tolerances on means, not rtol=1e-6 on instantaneous pointwise values.
- `DAField.C:1137` hard-codes `turbDict.subDict("RAS")`, but only fires when
  `primalBC` contains `useWallFunction`; default `primalBC = {}` keeps it dormant.
- ADR/ADF builds must be rebuilt before reverse/forward AD runs can use
  `DAContrailFoam` (original-mode `COMPILE_DAFOAM_NOAD=1` skips them);
  rebuild gated on the Phase D4 audit + explicit request.
- **Uncommitted in working tree:** runbook/prompt-pack status updates, the D1
  design doc (`DAContrailFoam_phaseD1_mean_objective_design.md`), and the
  session handover (`DAContrailFoam_session_handover.md`) from this session
  (checkpoint `6f7a7ca` itself is committed).

## Step 8 (Phase A): kResidual dimensions fix

`DADynamicKEqn.C` k-equation residual used `dimVolume*rhoDimensions()` where
the k-equation terms carry `rhoDimensions()*k_.dimensions()/dimTime`
(`[1 -1 -3]`, not `[1 2 -3]`). Fixed the `kRes` dimensions accordingly; smoke
test and `--residuals` now pass (`Total Residual Norm2 12447191.93`).

## Step 9 (Stage 3 / Phase B): primal time loop and equation parity

Committed as `6f7a7ca` (9 files, +288/−104). `solvePrimal` gained the outer
time loop with CASSANDRA ordering, `rhoEqnContrail.H`, ddtCorr fix in
`pEqnContrail.H`, and full write handling. Parity notes verified against the
reference case:

- `fvSolution/PIMPLE`: `consistent no`, `nOuterCorrectors 1`,
  `nCorrectors 2` — so standalone's `pimple.consistent()` branch
  (`pcEqn.H`) is never taken; DA's always-`pEqnContrail.H` is equivalent.
- `pEqnContrail.H` ports the non-transonic branch of CASSANDRA `pEqn.H`;
  transonic/pcEqn branches are rejected by design (matches
  `DAResidualContrailFoam`, documented in the file header).
- `rho = thermo.rho()` runs after the PIMPLE loop in both solvers.
- OF writes with `runTime.write()` every step (Time::write checks
  `writeTime`); DA uses `writeAdjStates` (reduceIO) for intermediate steps
  and `runTime.write()` on the last step.

## Phase C validation findings

### Gate runs (t = 1e-5 and 3e-5)

- Step 1: `p T O2 CO2 H2O rho U nut` bit-exact; `k` maxRelDiff 3.45e-6
  (energy-weighted `k/TKEsum` 2.23e-9). Source of the k seed: matrix bisect
  with instrumented kEqn dumps showed **diag bit-identical (0 diff)**, all
  dumped inputs bit-identical (k_int, rho_int, flux_int, inlet-boundary
  ν_eff/ρ/nut/k); only the explicit source vector differs (148,393 cells,
  max 1.56e-8, worst cell 210) — FP-level, not a structural bug.
- Step 3: `p T rho` species OK; `U` 5.75e-6, `k` 1.35e-2, `nut` 1.88 — the
  dynamic Germano model amplifies the seed (expected chaotic LES behavior).

### Twin 0.06 s runs (`da_long` vs `of_long`, endTime 0.3, writeInterval 0.06)

Both started from identical `0/` (byte-identical `diff -rq`), ran to
t≈0.076 and were stopped for the investigation; both wrote the t=0.06 step.
Comparison at t=0.06 (`scripts/bc_stats_006.py`):

| region | U | p | T | k |
|---|---|---|---|---|
| inlet patch | **0 (bit-exact)** | — | **0 (bit-exact)** | **0 (bit-exact)** |
| inlet-adjacent cells (rel) | 2.0e-5 | 2.0e-5 | 1.3e-5 | 4.6e-5 |
| outlet-adjacent cells (rel) | 0.168 | 2.3e-3 | 0.042 | 0.121 |
| worst cells anywhere (rel) | 0.306 | 2.5e-3 | 0.099 | 0.455 |

- `phi` flux balance: inlet sum matches to 1.9e-5 rel
  (−0.0813250 vs −0.0813265); outlet sum da 0.088664 vs of 0.085166 (+4.1%);
  outlet patch faces differ up to 79% face-wise but are consistently signed
  (da: faster/hotter/lower-p exhaust).
- Time-averaged fields (0→0.06, `fieldAverage`): `UMean` rel 3.5%,
  `TMean` 0.8%, `rhoMean` 1.0%; second moments (`UPrime2Mean` etc.) 5–10% —
  consistent with a short window + chaotic divergence.

### Outlet boundary-condition investigation (user-reported suspicion)

Verdict: **no outlet-BC treatment defect.** Evidence:

1. `0/` directories byte-identical (all BC types/values shared);
   `system/controlDict` differs only in `startFrom`; `constant/
   turbulenceProperties` differs only by DA's required `turbulence on;`.
2. Loop/call-order parity with standalone (equation order, `rho = thermo.rho()`
   placement, `correctBoundaryConditions` via the same OF field machinery);
   inlet patch values at t=0.06 are bit-identical — the solvers apply BCs
   through identical code and identical dictionaries.
3. Divergence grows monotonically from the inlet (FP-level) to the outlet;
   the worst differences are in the plume interior, not at the outlet. All
   outlet biases are mutually physically consistent (hotter + faster +
   lower-p exhaust = different plume arrival), i.e. the outlet BC
   (pressureInletOutletVelocity + waveTransmissive) is **transmitting** a
   diverged interior state, not generating it.
4. At step 1 the outlet patch values are identical by the same argument that
   gave bit-exact internal fields (identical adjacent cells + identical
   patch dicts + identical phi/dt evaluated by the same BC classes).

### VTK output naming (`da_long_1` vs `of_long_1685` — cosmetic)

Both directories are t=0.06 (`.vtm.series` `"time": 0.06` for both).
`foamToVTK` names output dirs `_ + runTime.timeIndex()` (foamToVTK.C:722),
and `Time::setTime` overwrites `timeIndex` from the per-time-state dict
`<time>/uniform/time` → `index` (Time.C:936) when present:

- standalone OF full write → `0.06/uniform/time` with `index 1685`
  (= solver iteration count at t=0.06) → `of_long_1685`;
- DA reduceIO intermediate write (`writeAdjStates`, per-field `.write()`)
  omits `uniform/time` → fallback to foamToVTK's directory enumeration →
  `da_long_1`.

So one suffix is the saved solver iteration (OF) and the other is the
converted-directory counter (DA) — exactly a write-metadata difference, not
a controlDict or physics difference.

## Phase D2 — `meanTOutlet` mean objective (implemented + validated)

### Modified files (in this changeset)

| file | change |
|---|---|
| `src/adjoint/DASolver/DASolver.C` (`calcAllFunctions`, store formerly at :369) | bounds guard: if `listIndex >= functionTimeSteps_[idxI].size()` grow to `listIndex+1` with zero-fill before the store; skip the store entirely when `listIndex < 0` |
| `work/scripts/stage3_primal_compare.py` (host `/Users/lbosc/dafoam-source-docker/work/scripts/`, not a git repo) | new `--func` flag (mode `da` only, rejects other modes): injects `daOptions["function"]["meanTOutlet"]` = `{type: patchMean, source: patchToFace, patches: [outlet], varName: T, varType: scalar, index: 0, scale: 1.0, timeOp: average, nStepsFrac: 1.0}` and prints `evalFunctions` after `solvePrimal` as `STAGE3: func meanTOutlet = <%.12e>` |

Rebuild (original mode, `COMPILE_DAFOAM_NOAD=1`): `DASolver.C` recompiled and
`libDASolver.so` relinked; authoritative log
`/workspace/logs/dafoam-Allmake-20261001-062527.log` ends with
`*** Build Successful! ***` and contains no `error` lines.

### Window / reset / finalization / restart behavior (as built)

- **Window.** `timeOp average` → `DASolver::getTimeOpRange` (`DASolver.C:442`):
  trailing window of `max(2, round(nStepsFrac*(listEnd+1)))` **steps** ending
  at `listEnd`. `nStepsFrac = 1.0` ⇒ `startIdx = 0` ⇒ the whole recorded
  history `[0, primalFinalTimeIndex_-1]`. An absolute `[t0, t1]` window is
  emulated with `endTime = t1`, `nStepsFrac = (t1-t0)/endTime` (D1 §8).
  Caveat: the window is step-count based, not time based — with
  `adjustTimeStep` (validation run: dt 1.2e-5 → 5.15e-5) a step fraction is
  not the same fraction of elapsed time; exact time windows need fixed dt or a
  time-based/dt-weighted range.
- **Reset.** `functionTimeSteps_` is allocated exactly once, in
  `setDAFunctionList()` (called from `createAdjoint.H`, i.e. at solver
  construction), sized `round(endTime/deltaT)` and zero-filled. There is no
  window-level reset and no serialization to disk. A second `solvePrimal` in
  the same process overwrites indices `0..newFinal-1`; `getTimeOpFuncVal` only
  ever reads up to `primalFinalTimeIndex_-1`, so stale tail entries are never
  observed.
- **Finalization.** `primalFinalTimeIndex_` is set at the end of
  `DAContrailFoam::solvePrimal` (`DAContrailFoam.C:208`) and on the
  residual/funcStd early-exit in `DASolver::loop` (`DASolver.C:226`).
  `getTimeOpFuncVal` is a pure re-read of the stored window → idempotent, no
  value to freeze; steps past the final index do not exist, so nothing can
  modify the reported mean after the run.
- **Restart.** The accumulator is in-memory only. On a restart with
  `startTime > 0` the new guard keeps the store in bounds (timeIndex starts at
  the restart index), but entries `0..startIndex-1` remain zero, so a
  `nStepsFrac = 1.0` mean would be **diluted by pre-restart zeros**.
  Recompute-from-t0 / replay (D1 §3) is still not implemented and is required
  before any adjoint (D3/D4) use.
- **Bounds guard rationale.** The list is sized from the *initial* deltaT;
  a dt that shrinks after start, or a nonzero restart timeIndex, overruns it
  (unguarded `scalarList::operator[]` write → heap corruption). The guard
  grows on demand with zero-fill; `listIndex < 0` (timeIndex 0) is skipped.

### Validation run (short copied case, `fieldAverage1` active)

Case `/tmp/stage3/da_func` = copy of `da_long/{0,constant,system}` with
`endTime 0.012`, `writeInterval 0.012` (so the final step is a writeTime);
`adjustTimeStep yes`, `maxCo 0.4`; `fieldAverage1` untouched (`timeStart 0`,
`executeInterval 1`, `writeControl writeTime`, `base time`).
Driver: `stage3_primal_compare.py --mode da --case /tmp/stage3/da_func --out
/tmp/stage3/da_func.npz --func`. Result: 266 steps, `primalFail=0`, 230 s
execution, no errors, `0.012/TMean` written.

- **`TMean` boundary values confirmed present**: `boundaryField` on all three
  patches, `type calculated`, `value nonuniform List<scalar> 2800` →
  fieldAverage *does* average boundary fields, so a patch comparison is valid.
- Ground truth via `postProcess -func tmeanOutlet -time 0.012` with
  `system/tmeanOutlet` = `{type surfaceFieldValue, regionType patch,
  names (outlet), operation areaAverage, fields (TMean), writeFields false,
  log true}` → `areaAverage(outlet) of TMean = 208.0159243 K`.

| quantity | value (K) |
|---|---|
| `evalFunctions` `meanTOutlet` — unweighted step mean (`DATimeOpAverage`) | **208.0155615012** |
| fieldAverage `TMean` outlet areaAverage — dt-weighted | **208.0159243** |
| difference (DA − OF) | **−3.628e-4 K = −1.744e-6 rel (−0.0002 %)** |

**The gap is entirely dt-weighting.** Both means recomputed offline from the
per-step `meanTOutlet:` and `Time =` lines of the same run:

- unweighted mean of the 266 per-step values = `208.0155614996` → agrees with
  `evalFunctions` to 7.6e-12 rel (Python→C++ plumbing and the `nStepsFrac=1.0`
  window are exact);
- dt-weighted mean (`dt_n = t_n − t_{n-1}`, min 1.2e-5 / max 5.15e-5) =
  `208.0159242540` → agrees with fieldAverage to 2.2e-10 rel, i.e. **identical
  sample set and identical weights**: both sample the post-step states
  `t1..tN` exactly once (no `t=0` sample — `funcObj.start()` does not
  average), fieldAverage weighting each sample by `dt_n`;
- unweighted − dt-weighted from the same per-step values = `−3.6275e-4 K`,
  matching the observed `evalFunctions − fieldAverage` gap to 5e-8 K.

So the only systematic discrepancy vs `fieldAverage` is the missing dt-weighting
in `DATimeOpAverage`: **1.74e-6 relative (3.63e-4 K) for this 0–0.012 s
window**. It is ~3 orders of magnitude inside the D1 acceptance gate (Phase C
`TMean` twin spread 0.8 %). If exact bit-level agreement with fieldAverage is
wanted, add a dt-weighted `timeOp` (the one-line option flagged in D1 §8);
`evalFunctions` itself is consistent with the unweighted definition it
implements.

### Guard-trigger run (`/tmp/stage3/da_guard`)

To exercise the resize path the case was set up so the pre-sized list is
smaller than the executed step count: `endTime 0.0006` + `maxDeltaT 5e-6` ⇒
list sized `round(0.0006/1e-5) = 60`, but **120 steps executed**, so the guard
ran on steps 61–120. The run completed (`primalFail=0`, no errors), the final
`evalFunctions` = `208.0000000000` equals the offline mean of all 120 stored
values, and every printed running average — including post-resize steps — read
back exactly, i.e. no out-of-bounds write or read occurred. Caveat: the outlet
`T` is still the uniform 208 K initial state that early, so the observable is
constant in this window; the run proves survival + correct readback across the
resize, not value diversity. The main `da_func` run (266 steps vs 1200
pre-sized) did not need the guard.

## Phase D2 hardening — Prompt 2 error handling (committed)

### What fails loudly now (previously silently wrong)

| case | pre-fix behavior | post-fix |
|---|---|---|
| `getTimeOpFuncVal` with `primalFinalTimeIndex_ == 0` (primal never ran / primal failed) | window `[0, -1]` → `avg /= 0` → **NaN returned silently** | `FatalError` "primalFinalTimeIndex_ == 0 … run solvePrimal first" |
| `getdFScaling` with `primalFinalTimeIndex_ == 0` | window check never matches → **0 returned silently** (wrong scaling) | same `FatalError` in `getdFScaling` |
| `getTimeOpFuncVal("wrongName")` | loop no-match → **0.0 returned silently** (`getdFScaling` was already fatal) | `FatalError` listing the configured function names |
| `getdFScaling("wrongName", …)` | already fatal (message did not include the name) | fatal, now includes the offending name |
| empty window `iEnd < iStart` inside `DATimeOpAverage::compute` | `avg /= 0` → NaN (and `dFScaling` → `1/0` = inf) | `FatalError` with iStart/iEnd/list size |
| empty window in `DATimeOpFinal::compute` | `valList[-1]` **out-of-bounds read** | same `FatalError` guard |
| empty window in `DATimeOpMax::compute` | KS mode `log(0)` = −inf, orig mode bogus `-1e16` | same `FatalError` guard |
| `DAFunctionPatchMean` with zero total face area | `value / areaSum_` → **NaN** | `FatalError` "Total face area … is 0" |

The empty-window guards in the three `DATimeOp` classes are backstops: every
externally reachable path (a `getTimeOpFuncVal`/`getdFScaling` call with an
empty window) is already blocked by the two `primalFinalTimeIndex_ == 0`
fatals, and `calcAllFunctions` only ever runs with `timeIndex >= 1`
(`listIndex >= 0`), for which `getTimeOpRange` always returns
`startIdx <= endIdx`. The guards make the invariant explicit for future
callers.

### Files changed

`src/adjoint/DASolver/DASolver.C` (`getTimeOpFuncVal`, `getdFScaling`),
`src/adjoint/DATimeOp/DATimeOpAverage.C` (both methods),
`src/adjoint/DATimeOp/DATimeOpFinal.C` (`compute`),
`src/adjoint/DATimeOp/DATimeOpMax.C` (`compute`),
`src/adjoint/DAFunction/DAFunctionPatchMean.C` (`calcFunction`).

Rebuild: `logs/dafoam-Allmake-20261001-073832.log` — all five files
recompiled (`Ctoo: …`), `libDASolver.so` relinked (07:38), `*** Build
Successful! ***`, `grep -c error` = 0.

### Verification (container `/tmp/stage3`, case `da_err` = `da_func` copy with
`endTime 0.00002`)

Script `prompt2_test.py <mode> <case>`; each failure case is its own process
because `abort(FatalError)` kills it (exit 134 = SIGABRT).

| mode | action | exit | observed |
|---|---|---|---|
| `noprim_val` | init with `function`, **no** primal → `evalFunctions({})` | 134 | `FOAM FATAL ERROR: primalFinalTimeIndex_ == 0 … getTimeOpFuncVal` |
| `noprim_scale` | init, no primal → `solver.getdFScaling("meanTOutlet", 0)` | 134 | same message from `getdFScaling` |
| `bogus_val` | 2-step primal → `solver.getTimeOpFuncVal("bogusFunc")` | 134 | `functionName "bogusFunc" not found in daFunctionPtrList_. Configured functions: ["meanTOutlet"]` |
| `bogus_scale` | 2-step primal → `solver.getdFScaling("bogusFunc", 0)` | 134 | `functionName "bogusFunc" not found in daFunctionPtrList_.` |
| `areasum` | function dict with `source: allCells` (leaves `faceSources_` empty) → fatal inside the primal loop | 134 | `Total face area of patchMean function "meanTOutlet" is 0 …` |
| sanity | normal path: `stage3_primal_compare.py --mode da --case da_err --func` | 0 | `primalFail=0`, `meanTOutlet = 2.080000000000e+02` (2 pristine steps, expected) |

The empty-window `DATimeOp*` guards could not be triggered from Python (the
DASolver-level fatals fire first), so they are verified by code-path analysis
above rather than by a run.

### New finding (follow-up, not fixed here)

An empty patch list (`"patches": []` with `source: patchToFace`) segfaults
during `PYDAFOAM` **construction** — PETSc reports `signal 11 SEGV`, then
`MPI_ABORT` (exit 59) — before `initSolver()` completes and before any of the
guards above are reachable (none of them run during init; only the unchanged
`DAFunctionPatchMean` constructor runs there). `-X faulthandler` and
`PETSC_OPTIONS=-no_signal_trap` did not yield a Python backtrace and no
`gdb`/`catchsegv` exists in the container, so the exact frame is unisolated.
Recorded as a follow-up; the `areaSum_ == 0` case was therefore verified via
`source: allCells` instead, which reaches `calcFunction` normally.

## Phase D3 Tier-1 execution — run results (2026-10-01)

Plan: `DAContrailFoam_phaseD3_sensitivity_plan.md` §5–§8. Executed in
`dafoam-dev` under `/tmp/stage3/d3_*`; analysis script
`scripts/d3_sensitivity_analysis.py` (`--dir`, `--t0`, `--t1`).

### Configuration and deviations from the plan

| parameter | plan §5 | executed | reason |
|---|---|---|---|
| mesh | 20/30/100 = 280,000 cells | **14/20/60 = 78,960 cells** (`generate_blockMeshDict.py`) | user-approved coarsening; 3.5× faster, identical for all runs (FD self-consistency unaffected) |
| time step | fixed `deltaT 1e-5` | fixed **`deltaT 1.25e-5`** | Co-limited by the xy cell (3.86 mm): `max\|U\|`=97.07 → Co_max = **0.3146 ≤ 0.4**; 1.25e-5 divides both window boundaries exactly |
| end time / window | 0.06 s, [0.02, 0.06] | unchanged | — |
| `nStepsFrac` | 0.6667 | 0.6667 → **last 3200 of 4800 samples** (t = 0.0200125…0.06) | plan's 4000/6000 counts assumed dt = 1e-5; window bounds unchanged |
| run set | J0 ×2, ±1 %, ±2 % | 6 matrix runs + `d3_j0s` (series cross-check) + `d3_t2p` probe to 0.15 s (diagnostic) | — |

Rate ≈ 0.6 s/step with 6 runs contended (≈ 17–30 min/run vs 86 min planned);
7 runs × ~600 MB fit the 8 GB Docker VM; no thermal warnings on the host
throughout (battery ≈ 30.9 °C, load ≈ 10/10 during the runs).

### J values (window [0.02, 0.06] s, `evalFunctions`, `primalFail = 0` everywhere)

| case | α (m/s) | J (K) |
|---|---|---|
| `d3_j0a` | 96.4 | 208.1350321309 |
| `d3_j0b` | 96.4 | 208.1350321309 (identical) |
| `d3_j0s` | 96.4 | 208.1350321309 (identical; + FO) |
| `d3_p01` | 97.364 (+1 %) | 208.1372536936 |
| `d3_m01` | 95.436 (−1 %) | 208.1322759207 |
| `d3_p02` | 98.328 (+2 %) | 208.1409050374 |
| `d3_m02` | 94.472 (−2 %) | 208.1296164240 |

### Gates (plan §8)

| gate | result | evidence |
|---|---|---|
| G1 determinism | **PASS** | `j0a` vs `j0b` final fields bit-identical (`--mode cmp`, maxAbsDiff = 0 on all fields); window series `j0a == j0b == j0s` array-equal; J strings equal |
| G2 dt sequence | **PASS** | identical `Time =` series, 4800 steps, all 7 runs |
| G3 plumbing | **PASS** | offline window mean vs `evalFunctions`: rel **5.704e-13** (≤1e-9); sample count 3200 = T_win/dt exactly; `nStepsFrac 0.6667` matches window |
| G4 stationarity | **FAIL** | half-means 208.0661450 / 208.2038084, diff **1.376e-01** vs σ_J = 4.834e-02 (calibrated z = 1.42) |
| G5 SNR | **FAIL** | \|ΔJ\| = 4.978e-03 (h=0.01) and 1.129e-02 (h=0.02) vs threshold 5√2σ_J = **3.418e-01** |
| G6 step-size | **FAIL** (formally, via G5) | raw slopes +0.2489 / +0.2822 per α̂ — same sign, dev 13.4 % (<25 %), but neither h is G5-valid |
| G7 primal health | **PASS** | `primalFail=0` ×7, series finite, Co_max = 0.3146 ≤ 0.4 |

Window statistics (baseline, [0.02, 0.06], N = 3200): σ_inst = 9.083e-02 K,
τ_int = 5.67 ms, σ_J = 4.834e-02 K.

FD table (plan window, with 95 % CI from plan §7 — CI dominated by the
non-stationarity-inflated σ_J, hence not interpretable):

| h | dJ/d(α̂) | dJ/dα (K per m/s) | curvature C |
|---|---|---|---|
| 0.01 | +0.2489 ± 6.701 | +0.002582 ± 0.0695 | −5.346 K |
| 0.02 | +0.2822 ± 3.351 | +0.002928 ± 0.0348 | +1.143 K |

### Diagnosis (why G4–G6 failed)

5 ms bin means of the baseline series: flat **plateau 208.026 K for
t = 0.005–0.030** (acoustic equilibration only), then the plume-arrival ramp
208.026 → 208.34 through the end of the run — the run stops *during* arrival,
so the window is dominated by drift, which inflates σ_inst/τ_int/σ_J ~100×.

Diagnostic probe `d3_t2p` (identical baseline, endTime 0.15, 12000 steps,
`primalFail=0`, J = 208.3224566202 over [0, 0.15]): arrival peaks near
t ≈ 0.065, then the outlet mean oscillates with **period ≈ 0.07 s** (crests at
0.065 / 0.135) on a slow residual rise (208.47 → 208.65). Every trailing window
≤ 0.15 still fails G4 (z = 1.15–1.58). σ_inst ≈ 0.1 K, τ_int ≈ 5–10 ms →
projection for the plan's Tier-2 window [0.1, 0.3]: σ_J ≈ 0.028 K →
5√2σ_J ≈ 0.2 K, i.e. an order of magnitude above the ΔJ differences measured
here — identifiability at that window length is **not guaranteed** and must be
re-measured, not assumed.

### Secondary evidence: pre-arrival plateau FD, window [0.01, 0.03]

Recorded only as a consistency check of the FD machinery (the outlet has not
yet seen the developed plume — not a substitute for the planned sensitivity):

- σ_inst = 2.151e-04 K, τ_int = 0.565 ms, σ_J = 5.111e-05 K; half-diff
  6.0e-05 → literal G4 fails but calibrated z = 0.59 (stationary within noise);
  SNR gate passes for both h (threshold 3.61e-04).
- slopes: **+0.028061** (h=0.01) vs **+0.028074** (h=0.02) per α̂ — dev
  **0.048 %**, same sign; curvatures −0.0036 / −0.0098 K (≈ 0);
  dJ/dα ≈ **+2.91e-04 K per m/s**.

### Verdict and next steps

- Tier-1 executed and recorded per plan rules: **G1/G2/G3/G7 pass** (platform
  is bit-reproducible, objective plumbing exact, runs healthy);
  **G4/G5/G6 fail** → per plan §6/§8 the sensitivity in [0.02, 0.06] is
  reported as **not identifiable at this window length** (no gradient claim).
- Escalation path per plan ("move t0 later / widen the window"): Tier-2
  window [0.1, 0.3] at endTime 0.3 (24000 steps, `nStepsFrac` 0.6667 still
  exact). **Deferred by user decision 2026-10-01** (stop at Tier-1).

### Method notes

- Every run logs the per-step objective (`meanTOutlet: <inst> average: <run>`
  lines, 4800 of them) → any trailing window's J is computable offline for
  every run; validated against `evalFunctions` to 5.7e-13. The extra
  `surfaceFieldValue` FO in `d3_j0s` writes a single appending `.dat`
  (needs `name <patch>;` — OF-2506 rejects the older `patch`/`patches`
  selection keys) and matches the log series to text precision (5e-8).
- G4's literal `< 1σ_J` threshold is conservative: for stationary data the
  half-difference has σ = 2σ_J, so ~68 % of stationary windows fail it; the
  analysis script therefore also reports z = halfdiff/(2σ_J).
- Adjoint status (corrects the prompt pack): `libDASolverADR.so` (Sep 21)
  **does** contain 28 `DAContrailFoam` symbols but predates the D2/Prompt-2
  edits; `libDASolverADF.so` (Sep 15) has **none**. Adjoint functionality
  remains unavailable until a joint ADR/ADF rebuild (still gated).

## Phase D4 — ADR/ADF rebuild + gates G1–G5 (in progress, session 2026-10-01)

Execution of `DAContrailFoam_phaseD4_adr_audit.md`. User decisions: Tier-2
[D3] deferred ("costly on my local laptop; go back to Tier-2 later");
option **B** (source patch, below) approved over patchelf-shadow option A
on robustness. **No "ADR support" claim anywhere until gate G5 passes.**

### D4 rebuild (COMPLETE)

- Runner: `work/scripts/build_ad_adf.sh` (→ `/workspace/scripts/build_ad_adf.sh`),
  launched `docker exec -d dafoam-dev bash --noprofile --norc /workspace/scripts/build_ad_adf.sh`.
  OOM-safe: `/tmp/wmake-shim/wmake` rewrites bare `-j` → `-j2` (container has
  10 cores but cgroup `memory.max` = 7.25 GiB; AD `cc1plus` gets OOM-killed at
  10-way parallelism), `pin_env()` re-fronts the shim after every env source,
  `set -e` disabled while sourcing OF env (`pop_var_context`), real status via
  exit codes (upstream `Allmake` `&&`-chain masks failures and its wrapper
  status file lies).
- Result: status `/workspace/logs/dafoam-Allmake-status.txt` =
  `SUCCEEDED time=2026-10-01T11:15:01+00:00`, log
  `dafoam-Allmake-20261001-105945.log`, includes `pip install .`
  (`Successfully installed dafoam-5.1.1`). `dafoam/libs/ADR/` and
  `dafoam/libs/ADF/` both fresh; this supersedes the D3 "stale ADR/ADF"
  note (28-symbol finding) — `libDASolver{ADR,ADF}.so` now postdate D2.

### G1 debugging chain (all fixes recorded, in order)

| # | Failure | Fix |
|---|---------|-----|
| 1 | binary `polyMesh/points` unreadable under codi scalar (`binaryBlock` IO error) | re-`blockMesh` with `writeFormat ascii` |
| 2 | `::sqrt(codi)` etc. hard errors (ADL can't find OF functions for codi types) | unqualified `sqrt/tanh/atan2/sin/cos` in the 21 coded-BC dicts (numerically identical in double mode) |
| 3 | `ld: cannot find -lOpenFOAM -lfiniteVolume -lmeshTools` | root cause + option-B patch (below) |
| 4 | `FOAM FATAL IO: Unescaped '\n' while reading string` (`0/T`) | OF dict strings **cannot contain real newlines**; `\n` escapes are kept **literal** (NOT decoded) → dict-only "second `LIB_LIBS` assignment" trick is impossible; `codeLibs` line removed from all 21 files |
| 5 | bash executed `d4_g1_adr_init.py` as a shell script ("File name too long", `syntax error near '('`) | an env script in the `loadDAFoam`/`AD bashrc` source chain iterates `"$@"` and dot-sources file-like args → `d4_adr_env.sh` now saves `CMD=("$@")`, `set --` before sourcing, `exec "${CMD[@]}"` (also fixed: `exec "$@"` after `set --` was a silent no-op — launch died with exit 0 and empty log) |
| 6 | ADR primal diverges: `DILUPBiCGStab: Solving for h` → `Final residual 1.59e+11` on iteration 1, then `solution singularity` on `h`/`k`/`U` (assembly is fine: `initRes` matches original to 16 digits; `smoothSolver`/`GAMG`/`diagonal` unaffected; identity preconditioner also fails) | **root cause #6, below**: OF's generic `sumProd` uses the `scalarProduct`/`&&` ("dotdot") operator, wrong for scalar-like codi types → `gSumProd` garbage → BiCG/CG `alpha/omega` wrong. Fixed by a scalar `sumProd` specialization in `scalarField.{H,C}` + `libOpenFOAM` rebuild |
| 7 | `wmake libso -j2` → `wmake error: could not change to directory '-j2'` | wmake usage is `wmake [OPTION] [dir]` → **`wmake -j2 libso`** (the `-j`→`-j2` shim is only for the bare `-j` form) |
| 8 | final link fails `/bin/ld: cannot find -lPstream` (`src/OpenFOAM/Make/options:27`; the image ships only `libPstreamADR.so`/`libPstreamADF.so`, in `lib/dummy` + `lib/sys-openmpi`, with no SONAME) | `Make/options` → `-lPstream$(WM_AD_MODE)` (backup `Make/options.orig-d4`); NEEDED comes out `libPstreamADR.so` as before. Note: touching `Make/options` makes wmake regenerate the makefiles → **all 601 objects recompile** (~18 min), not just a relink |
| 9 | union `PYDAFOAM` init path breaks under ADR (double `initSolver()` fatals, pyofm fatals *after* ADR `initSolver`, `setPrimal*` take the double-first path) | official `scripts/d4_g1_adr_init.py` now patches `_initSolver` (construct both bindings, run `_readMeshInfo` **before** ADR `initSolver`, skip double `initSolver`), caches `_readMeshInfo`, and routes both `setPrimal*` to `solverAD` |

### Root cause #6 — OF's generic `sumProd` uses the `&&` (dotdot) operator

The failure was **not** the environment (an ADR-only process that never loads
the original solver still failed identically), not the assembly (after one
`GaussSeidel`-solved step 1 the ADR `p` `initRes` matched the original run to
16 digits), and not DILU specifically (`preconditioner none` failed too).
`GaussSeidel`/`GAMG`/`diagonal` were unaffected because they only need
`gSumMag`/`gSumSqr` (unary) and direct coefficient loops.

The culprit is `src/OpenFOAM/fields/Fields/Field/FieldFunctions.C:488`:

```cpp
TFOR_ALL_S_OP_F_OP_F(resultType, result, +=, Type, f1, &&, Type, f2)
```

which expands to `result += f1[i] && f2[i]` — OF's `scalarProduct` "dotdot"
operator, correct for `Vector`/`Tensor` (where `&&` *is* the dot product) but
a **logical-AND count** for scalar-like types. `double`/`float` mask this with
`*` specializations in `scalarField.{H,C}`; codi `ActiveType` (= `scalar` when
`WM_AD_MODE=ADR/ADF`) had none, so `gSumProd` returned "how many nonzero
pairs", not the inner product → BiCGStab's `alpha = gSumProd(rA,rAyA)/...` ≈ 1
and `omega = gSumProd(tA,sA)/gSumSqr(tA)` garbage → divergence. The same
`&&`-based line exists in v2506, so it is a latent upstream OF bug that only
codi exposes.

**Fix** (option B, backups `scalarField.H.orig-d4` / `scalarField.C.orig-d4`):

- `scalarField.H` (after the `double` declaration): declaration
  `template<> scalar sumProd(const UList<scalar>& f1, const UList<scalar>& f2);`
- `scalarField.C` (after the `double` definition): the definition with `*`
  instead of `&&`, mirroring OF's own `double`/`float` specializations.

A **declaration in the header is mandatory**: `Field.H` includes
`FieldFunctions.C`, so without it every consumer TU inlines the broken generic
(confirmed: pre-fix `libOpenFOAMADR.so` exported no scalar-ActiveType
`sumProd` and no undefined reference either). After the rebuild,
`scalarField.o` defines it (`T Foam::sumProd<codi::ActiveType<...>>(...)`)
and `PBiCGStab.o` carries it as `U` → it calls the specialization.

`scalarProduct<arg1,arg2>::type` is `pTraits<arg1>::cmptType`
(`primitives/VectorSpace/products.H:153`) → for `scalar` it is `scalar`, so
the specialization signature matches the primary template.

Consumers of `gSumProd`/`sumProd` for scalars are only
`{FPCG,PBiCG,PBiCGStab,PCG,PPCG}.C`, `PBiCCCG.C` and `scalarField`/
`complexField` — all inside `libOpenFOAM`, so only that lib had to be
rebuilt (per mode: ADR done, ADF pending).

### Root cause #3 and the approved fix (option B)

OF-AD's `codedFixedValue::prepare()` (and identical code in `codedMixed`)
hardcodes unsuffixed lib names in the generated dynamicCode `Make/options`:

```cpp
// src/finiteVolume/fields/fvPatchFields/derived/codedFixedValue/
//   codedFixedValueFvPatchField.C  (~line 117, same in codedMixed)
      + "\n\nLIB_LIBS = \\\n"
        "    -lOpenFOAM \\\n"          // → patched to -lOpenFOAM$(WM_AD_MODE)
        "    -lfiniteVolume \\\n"       // → -lfiniteVolume$(WM_AD_MODE)
        "    -lmeshTools \\\n"          // → -lmeshTools$(WM_AD_MODE)
      + context.libs()
```

Unsuffixed libs do not exist under `WM_AD_MODE=ADR/ADF` (the AD platform only
has `lib*ADR.so` / `lib*ADF.so`). Patch applied 2026-10-01 to **both** files;
`codeLibs` dict entries (the rejected append-only workaround) removed from the
21 `0/` files of `/tmp/stage3/d4_g1`. `$(WM_AD_MODE)` make-expansion is the
proven pattern (used throughout DAFoam's own `Make/options`). Rejected
alternatives: patchelf SONAME-shadow libs (stale-copy trap, mandatory
LD-order flip = silent ABI hazard), symlink/no-SONAME (mixed process would
bind the original double lib → dlopen undefined symbols).

Known gap (not patched, not needed by this case): `codeStream.C` in
OpenFOAM core has the same hardcode — needed only if a case uses
`#codeStream` (grep count in `d4_g1/0/` = 0).

### G1 PASSED (2026-10-02)

```text
G1: case=/tmp/stage3/d4_g1
G1: ADR initSolver done
G1: INIT_OK elapsed=77.3s
G1: ADR_PRIMAL primalFail=0 elapsed=216.4s
G1: PASS (ADR init + primal + coded-BC compile OK)
EXIT=0
```

Evidence: log `/workspace/logs/g1_gate_official.log`; pristine case
(`/tmp/stage3/d4_g1`, **unmodified DILU/PBiCGStab config** — no solver
downgrades), fresh `dynamicCode` (9 coded BCs + `turbulenceScales_dynamicKEqn`
compiled and linked, `fieldAverage1` ran), 100 steps, **zero**
`singularity`/`nan` solves. Baselines: original mode `primalFail=0` 40 s;
ADR pre-fix diverged on step 1; the `smoothSolver` fallback
(`/tmp/stage3/d4_g1_diag10`, 397 s) is **no longer needed**.

Verified-then-discarded candidates: downgrading all five `PBiCGStab`/`DILU`
entries to `smoothSolver` (passes but deviates from the validated D3 config);
LD_PRELOAD shim (impossible — the pre-fix scalar `sumProd` was fully
inlined, no symbol to override).

### G2 PASSED (2026-10-02) — residual parity, original vs ADR

Cross-process (per the audit: no mixed-process comparison), same case dir and
same states, two envs:

| | original | ADR |
|---|---|---|
| env | `scripts/d4_orig_env.sh` (loadDAFoam only, asserts `WM_AD_MODE` empty) | `D4_AD_MODE=ADR d4_adr_env.sh` |
| script | `scripts/d4_g2_residual_parity.py orig <case>` | same with `adr` |
| log | `logs/g2_residual_orig.log` | `logs/g2_residual_adr.log` |
| result | `n=950516 norm2=5205369.2529319227 absmax=1400533.6289946034` | **identical** |

Verdict (`scripts/d4_g2_compare.py`, log `logs/g2_compare.log`):

```text
G2: max_abs_diff=0
G2: elements differing at all: 0 / 950516
G2: PASS (max elementwise rel 0 <= 1e-10)
EXIT=0
```

Bitwise equality across all 950 516 residual entries — stronger than the
required ≤1e-10. Uses `getResiduals(double*)` (which calls
`updateStateBoundaryConditions()` + `calcResiduals()` itself and returns
full-precision doubles) instead of `calcPrimalResidualStatistics("print")`,
whose `Info` stream only carries 6 significant digits. `dynamicCode/` was
cleared before each run, so the coded BCs compiled fresh against v2506
(`linux64GccDPInt32Opt`, empty `WM_AD_MODE`) and against ADR — confirming the
`$(WM_AD_MODE)` patch works in both modes.

### G3 (2026-10-02) — checkpoint/replay integrity

Case `/tmp/stage3/d4_g3` (copy of `d4_g1`) changed two ways, both required:

- `writeControl timeStep; writeInterval 1` — `writeAdjStates` is gated by
  `runTime.writeTime()` (`DAContrailFoam.C:190-192`), so the inherited
  `adjustableRunTime`/`writeInterval 0.00125` wrote only the final time dir
  and there was no checkpoint set at all.
- `writePrecision 16` (case ships 10) — the audit's ≤1e-12 round-trip bar
  cannot be met at 10 significant digits.

Script `scripts/d4_g3_replay.py`, ADR env, `unsteadyAdjoint.mode =
timeAccurate`, `function.meanTOutlet` with `nStepsFrac 0.5`, log
`logs/g3_replay.log`:

| check | result |
|---|---|
| primal | `primalFail=0`, n=950516 |
| checkpoint set | **101** dirs, `0` … `0.00125` = all 100 steps |
| `getdFScaling` | nonzero at **50..99** (50 of 100), contiguous, all `0.02 = 1/50`; every out-of-window index exactly `0` → 1/N in-window, 0 out-of-window ✓ |
| `primalFinalTimeIndex_` | valid — Prompt-2's fatal did **not** fire ✓ |
| replayed states vary | max step-to-step change > 0 → per-step data really is loaded ✓ |
| final round trip | abs `5.4569682106375694e-12`, scale `16273.161054400569` → **rel `3.3533547614966317e-16`** |

The single `[FAIL]` was my own check comparing the *absolute* round trip to
1e-12; the gate's bar is on the states, and relative it is machine epsilon.
The script now normalizes by `max|primal_final|` and prints `G3: PASS` on a
re-run — the numbers above are the evidence.

**Finding (fixed 2026-10-05) — case-setup gap:** `0/` contained no `phi`.
`readStateVars` `MUST_READ`s every state, and the first three steps need
time levels at/before t=0 that only exist in the hand-provided `0/` folder
(the write sits *inside* the time loop, so the solver never writes time 0).
Observed fatal: `cannot find file ".../0/phi"`. DAFoam's own `mphys`
`readZeroFields` path calls `readStateVars(0.0, deltaT)` before the primal
(`mphys_dafoam.py:1487`), so the unsteady adjoint could not run on this
case until every state field was in `0/`.

**Fix:** `cp /tmp/stage3/d4_g3/0.00125/phi /tmp/stage3/d4_g3/0/phi` (the
full final write; the `reduceIO` checkpoint dirs omit `rho`/`nut`/`alphat`/
`N2`, which are not states). State completeness in `d4_g3_replay.py` is now
the full state set from `DAStateInfoContrailFoam.C` —
`(p, T, O2, CO2, H2O, U, phi, k)` — printed as an actual list (empty `[]`
= complete), and the replay walks **all 101 checkpoints** because `0/` is
now complete (the old "skip steps with missing oldTimes" fallback is kept
as a safety net). `0/` headers carry `arch "LSB;label=32;scalar=128"`; this
is harmless — `IOobjectReadHeader.C` only sets metadata on ascii reads.

**Re-run (2026-10-05), ADR env, `logs/g3_replay.log`:**

| check | result |
|---|---|
| state completeness | `G3: 0/ missing state fields: []` ✓ |
| replay | `replaying 101 checkpoints (t from 0 to 0.00125); 0/ complete so no step is skipped` → `replayed 101 checkpoints (max step-to-step state change 619.84…)` ✓ per-step data really varies |
| final round trip | abs `5.4569682106375694e-12`, scale `16273.491132177729` → **rel `3.3532867448752002e-16`** ≤ 1e-12 ✓ |
| all checks | `[OK] checkpoints >= steps+1`, `[OK] 0/ holds every state field`, `[OK] dFScaling window`, `[OK] dFScaling in-window value 1/N`, `[OK] final state round trip <= 1e-12 (relative)`, `[OK] replay loaded varying per-step states` |
| result | **`G3: PASS`, `EXIT=0`** |

Note: `0/phi` being *present* changes step-1 convection vs any previous run
of this case (`phi` is `READ_IF_PRESENT` in
`src/include/compressibleCreatePhiPython.H`); `pEqnContrail.H` rebuilds phi
every corrector and `ddtCorr` is zero on step 1, so the effect is confined
to step 1. No case ever had `0/phi` before.

### Current state (2026-10-02 ~14:10 UTC) — superseded by "Current state (2026-10-05)" below

- **Both AD modes carry the sumProd fix**: `libOpenFOAMADR.so` (24 933 632 B,
  NEEDED `libPstreamADR.so`) and `libOpenFOAMADF.so` (19 944 920 B, NEEDED
  `libPstreamADF.so`), each verified to define exactly one
  `sumProd<codi::ActiveType>` and leave none undefined. Pre-fix copies
  backed up in `/workspace/logs/backups/`
  (`libOpenFOAM{ADR,ADF}.so.pre-sumProd-fix-*`).
- Patched files (backups `*.orig-d4`): `scalarField.{H,C}`,
  `src/OpenFOAM/Make/options`, plus the earlier `codedFixedValue`/
  `codedMixed`, `finiteVolume/Make/options` and the two functionObject
  `$(WM_AD_MODE)` patches.
- Build logs: `libOpenFOAM-ADR-rebuild.log` (first attempt, failed at
  `-lPstream`), `libOpenFOAM-ADR-relink.log` (EXIT=0),
  `libOpenFOAM-ADF-rebuild.log` (EXIT=0).
- Gates: **G1 PASS, G2 PASS, G3 PASS** (above; G3 re-run 2026-10-05 with
  `0/phi` in place → `G3: PASS`, `EXIT=0`). Next: **G4**.
- New gate scripts: `d4_orig_env.sh`, `d4_adr_env.sh`,
  `d4_g1_adr_init.py`, `d4_g2_residual_parity.py`, `d4_g2_compare.py`,
  `d4_g3_replay.py`, `d4_rebuild_libOpenFOAM.sh` (all committed to
  `d4_gate_scripts/` in this repo; the originals live in the host
  `work/scripts/`, which is what `/workspace/scripts` maps to).

### Restart commands

```bash
# 1. G1 (re-runnable; clears dynamicCode first so the compile is exercised)
docker exec dafoam-dev bash --noprofile --norc -c 'rm -rf /tmp/stage3/d4_g1/dynamicCode'
docker exec -d dafoam-dev bash --noprofile --norc -c \
  'cd /workspace && D4_AD_MODE=ADR /workspace/scripts/d4_adr_env.sh \
   bash -c "python /workspace/scripts/d4_g1_adr_init.py /tmp/stage3/d4_g1" \
   > /workspace/logs/g1_gate_official.log 2>&1; echo "EXIT=$?" >> /workspace/logs/g1_gate_official.log'
# expect: G1: PASS + EXIT=0 (see G1 PASSED block above)

# 2. ADF rebuild of libOpenFOAM (needs -j2 BEFORE the target)
cp -p /home/dafoamuser/dafoam/OpenFOAM/OpenFOAM-AD/platforms/linux64GccDPInt32OptADF/lib/libOpenFOAMADF.so \
      /workspace/logs/backups/
D4_AD_MODE=ADF /workspace/scripts/d4_adr_env.sh bash /workspace/scripts/d4_rebuild_libOpenFOAM.sh \
  > /workspace/logs/libOpenFOAM-ADF-rebuild.log 2>&1
# wmake emits the unsuffixed name (Make/files has no AD suffix) -> rename it
# in the same dir:
#   mv .../platforms/linux64GccDPInt32OptADF/lib/libOpenFOAM.so \
#      .../platforms/linux64GccDPInt32OptADF/lib/libOpenFOAMADF.so
# then verify: nm -C --defined-only ... | grep -c "sumProd<codi::ActiveType" == 1

# 3. G3 (re-runnable; primal ~5 min, replay ~15 min — ascii 16-digit
#    checkpoint reads are I/O bound, ~4.8 GB total). Expect the [OK] lines
#    for checkpoints / dFScaling window / in-window 1/N / varying states,
#    round-trip ~3.35e-16 rel, then "G3: PASS" and EXIT=0.
docker exec -d dafoam-dev bash --noprofile --norc -c \
  'rm -rf /tmp/stage3/d4_g3/dynamicCode; cd /workspace && \
   D4_AD_MODE=ADR /workspace/scripts/d4_adr_env.sh \
   bash -c "python /workspace/scripts/d4_g3_replay.py /tmp/stage3/d4_g3" \
   > /workspace/logs/g3_replay.log 2>&1; echo "EXIT=$?" >> /workspace/logs/g3_replay.log'

# watch it (host is zsh — quote everything):
docker exec dafoam-dev bash --noprofile --norc -c \
  'grep -n "G3:\|EXIT=" /workspace/logs/g3_replay.log | tail -20'
```

**Before G4/G5**, the case's `0/` must contain every state field including
`phi` (G3 finding above): `cp <ckpt>/0.00125/phi <case>/0/` — **done for
`d4_g3` (2026-10-05)**; the G4 case is cloned from it. Re-run G3 and
require `0/ missing state fields: []`. `dynamicCode` must be removed
whenever `WM_AD_MODE` changes.

Case `d4_g1` = copy of `d3_base` (both container-local `/tmp/stage3/`) with
`endTime`/`writeInterval` 0.00125 (100 steps), `writeControl
adjustableRunTime`, ascii mesh, unqualified math in the BCs, no `codeLibs`.
If container `/tmp` is lost: `cp -r /tmp/stage3/d3_base /tmp/stage3/d4_g1`
recreates the base, then re-apply those four edits (and `blockMesh` with
ascii `writeFormat`). `/tmp/wmake-shim/wmake` (417-byte `-j`→`-j2` rewrite
wrapper, falls back through `$PATH` for the real wmake) must be recreated
if `/tmp` is wiped.

### Gates remaining

- **G1 PASS (2026-10-02)** — ADR build + coded-BC compile + 100-step ADR
  primal (evidence above).
- **G2 PASS (2026-10-02)** — residual parity, bitwise identical across
  modes: 950 516 residuals, `max_abs_diff = 0` (evidence above).
- **G3 PASS (2026-10-02, re-run PASS 2026-10-05 with `0/phi` fixed)** — 101
  checkpoints, `getdFScaling` 1/N in-window (50..99) and 0 outside,
  `primalFinalTimeIndex_` valid, final-state round trip **3.35e-16
  relative**, `0/ missing state fields: []`, no checkpoint skipped
  (evidence above).
- **G4** derivative plumbing without chaos — (a) short-window `meanTOutlet`
  derivative for an existing differentiable input on a fixed-dt window;
  (b) instrument the §7 non-smooth inventory for activity in that window.
  **Status 2026-10-05: mechanism + (b) G4b DONE; (a) FD side PASS, AD
  side blocked with G5 — see "G4/G5 work" below.**
- **G5** FD acceptance — fixed-dt window `endTime 0.012`, objective
  `meanTOutlet`, control = jet velocity scale α, central difference with
  h ∈ {0.005, 0.01, 0.02}, `|dJ/dα|_AD − |dJ/dα|_FD| / |dJ/dα|_FD ≤ 1e-4`
  with D3's R1–R4 gates (audit §9). **Status 2026-10-05: FD/R1–R4 PASS,
  SNR FAIL (decision D-c), acceptance not evaluable (no AD number —
  decisions D-a/D-b) — see "G4/G5 work" below.**
- **G6** record — G1–G5 evidence in the runbook, prompt-pack ADR/ADF bullets
  flipped to verified.

Record every gate's evidence here; ADR-support claim only after G5.

### Environment gotchas (verified this session)

- `d4_adr_env.sh` = union env: `loadDAFoam.sh` + `WM_AD_MODE` sed +
  `OpenFOAM-AD/etc/bashrc` + original v2506 lib dirs appended (AD dirs stay
  first; SONAMEs disjoint so both instances' `.so`s resolve in one process).
  `D4_AD_MODE=ADR|ADF` now parameterizes it.
- OF dict strings: real newlines rejected, `\n` NOT decoded → never rely on
  newline embedding in `.dict` values.
- wmake objects live under `OpenFOAM-AD/build/<WM_OPTIONS>/src/...`; keep
  `-j` ≤ 2 (OOM).
- Host is zsh: bare `===` in a command → `== not found`; `pgrep -f` matches
  its own command line (filter with `pgrep -x` / `grep -v grep`).

### G4/G5 work — sessions 2026-10-03..05 (FD complete and PASS; AD number blocked on 3 decisions)

> **SUPERSEDED 2026-10-06 — read the "DECISIONS TAKEN — 2026-10-06" block and
> "Session 2026-10-06 (later)" further down instead.** The three blockers below
> were all resolved or re-classified: D-a was implemented (blocker 3's `calcPCMatWithFvMatrix`
> **ported and then proven harmful** — still to be reverted; the T bug in blocker 2
> **fixed and verified**), D-b = coarse mesh (blocker 1), and the remaining
> obstacle is now the shell's **U block**, not the T rows. The `adjEqnSolMethod`
> note at line ~1288 ("still fixedPoint") is likewise superseded: the real sweep
> must use `"Krylov"`.

**Headline.** The G4 mechanism, the G4b instrumentation and the entire
G5 **FD side** are done: **G7 + R1–R4 PASS, FD step-size consistency PASS**
(evidence: `logs/g5_analysis.log`, canonical re-run 2026-10-05). What is
missing is the **AD number**: forward ADF is numerically dead (measured),
so G5's AD derivative must come from the ADR unsteady reverse (Krylov)
sweep. That sweep was root-caused this session — three blockers, each
with hard evidence below: (1) a **full-mesh memory wall** (~20 GB needed
vs 7.75 GiB VM / 16 GiB host), (2) a **DAContrailFoam-specific bug that
makes DAFOAM's matrix-free adjoint operator singular in all T rows**, and
(3) **no usable preconditioner** — the upstream-intended
`calcPCMatWithFvMatrix` is an unimplemented fatal stub for this solver.
Blockers (2) and (3) need C++ changes (violating the session's
zero-C++-changes convention → user approval required); (1) needs a
resource decision. **No AD number exists ⇒ no acceptance verdict ⇒ G6
blocked; no "ADR support" claim anywhere yet** (audit §9, G5 = line 199).

#### G4 mechanism and case matrix — DONE (zero C++ changes)

- Control = jet velocity scale α, patch-variable: `alphaJet` is
  lazy-created inside the `0/U` inlet **codedFixedValue** BC; the driver
  (`scripts/d4_g4_run.py`) does `_refresh_inlet_bc` →
  `da.solverAD.set_solver_input("alphaJet","patchVar",1,[1.0],[0.0])` →
  `_refresh_inlet_bc`, deduped by `id()` across `solverAD`/`solver`.
  Recorded as audit §5's patchVar input path.
- `scripts/d4_alpha_setup.py` (case builder) extended this session:
  `--writeControl {adjustableRunTime,timeStep}` (dest `write_control`,
  required because **reduceIO only writes time dirs when `writeControl
  timeStep; writeInterval 1`** — the G3 pattern), `--writeInterval 1`,
  and `patch_fv_schemes` injecting `div(pc) bounded Gauss upwind` into
  `system/fvSchemes` (marker `divSchemes\n{\n`) with a "div(pc) in
  fvSchemes" check — DAContrailFoam's residual needs it when `isPC`.
- All 10 G5 cases rebuilt under container `/tmp/stage3/`:
  `d4_g5_{j0a,j0b,p005,m005,p01,m01,p02,m02}` (FD doubles, full mesh
  78,960 cells, `endTime 0.012`, dt 1.25e-5 fixed, 960 steps,
  `meanTOutlet` `timeOp average` `nStepsFrac 1.0`, α baseline `jetVal
  96.4`), `d4_g4b` (instrumentation), `d4_g5_adr` (ADR build,
  `writeControl timeStep; writeInterval 1` → ~46 GB projected for 960
  steps, 401 GB free; `d4_g3` reference = 4.8 GB/100 steps).

#### G4b non-smooth instrumentation — DONE (physics-neutral)

Run on the 960-step baseline (`logs/g5_g4b.log`): `KKmin` roundoff-level
(−1.1e-16 … −5.6e-16) with `nNeg>0` in 182/960 steps (the
`max(KK,0)` site fires but at roundoff); species `CO2/H2O` min = 0,
`nNonPos` = all cells every step (**structural clamp**, `Y.clamp_min` at
`YEqnContrail.H:39,46`); `kmin ≈ 1.95e-6 > 0` (k-floor inactive); no
`pressureControl` limit output. `J = 208.015822339389359` **identical**
to the no-FO baseline ⇒ the G4b field objects are physics-neutral.

#### G5 FD matrix and gates — COMPLETE (`logs/g5_analysis.log`, EXIT=1)

- J0 (baseline, 960 steps) = **208.015822339389359 K**.
- FD central differences: h=0.005 → **1.744280e-02** (J+ 208.01590960206801,
  J− 208.015735174095); h=0.01 → **1.743923e-02**; h=0.02 →
  **1.743741e-02**; Richardson ≈ 1.74398e-02 … 1.74440e-02.
- **PASS:** G7 primal health (all 9 runs `primalFail=0`, finite, EXIT=0);
  **R1** j0a/j0b bit-identical (`max|diff|=0`); **R2** identical `Time=`
  series across all 9 runs; **R3** offline window mean vs
  `evalFunctions` rel = **9.564e-16** (≤1e-9); **R4** sample count 960 =
  T_win/dt exactly; **G6** step-size consistency (h=0.01/0.02 within
  25%, same sign).
- **FAIL:** **D3 SNR rule at every h** — sampling noise `sigma_inst` =
  1.248804e-02 K, `tau_int` = 164.8 samples, **sigma_J = 7.317205e-03 K**,
  threshold `5√2·sigma_J` = **5.174046e-02 K** vs |J+−J−| ≤ 6.9750e-04
  (fails by ~74–100×; `N_eff = 2.9`). **Interpretation is a pending user
  decision** (literal SNR makes the established FD evidence unusable;
  candidate = pre-register a clip-relaxed tolerance *before* any valid AD
  number is seen — decision D-c below).
- **Acceptance not evaluable:** AD value read from `logs/g4_adf.log` is
  the dead-forward-mode garbage `4.98958142305383537e+30`
  (relAD 2.861e+32).

#### AD number path — what was established this session

1. **Forward ADF is numerically dead (measured, do not retry).**
   Under `CODI_ADF`, `getTimeOpFuncVal` returns `funcVal.getGradient()`
   → dJ/dα = 4.989e+30; the forward tangent diverges from step ~65 of
   960. Under `CODI_ADR` the same call returns the correct **value**
   (100-step probes: 207.99999999999775 vs 208.00000000000026 after the
   `normalizeResiduals` fix — roundoff-level, irrelevant vs 1e-4).
   ⇒ G5's AD number must come from the **ADR reverse unsteady loop**
   (mirror `mphys_dafoam.py:1455–1810`).
2. **ADR reverse driver:** `scripts/d4_g5_adr_reverse.py` — direct
   `da.solverAD.*` plumbing (bypasses `self.solver`, which is constructed
   but `initSolver()`-skipped by `patch_adr_union_path`, G1 pattern),
   controlDict time parsing (`getDeltaT`/`getEndTime`/`getStartTime` are
   **banned under AD** — `DASolvers.H:344,451,462`), RSS logging, and
   `make_options()` fixes required for this solver:
   `maxResConLv4JacPCMat` = full default dict **+ O2Res/CO2Res/H2ORes: 2**
   (else `calcdRdWT` fatals "H2ORes not found") and `normalizeResiduals`
   = full default list **+ O2Res/CO2Res/H2ORes** (the `DAMacroFunctions.H`
   macro volume-weights ×`mesh.V()` any residual **not** in the list →
   inconsistent dRdWTPC/KSP row scaling; primal effect is roundoff
   2.5e-12).
3. **Per-step checkpoints required:** ADR sweep needs a time dir every
   step (`readStateVars` levels 0/1/2 per step). Cases must be built with
   `--writeControl timeStep --writeInterval 1`.
4. **Memory wall (measured, full mesh infeasible here).** Coarse
   (9,870 cells / 119,189 adjoint states): state→function VJP tape
   ≈ +0.8–1.1 GB; matrix-free residual tape (held during KSP)
   ≈ +2.4 GB → peak **4.8 GB**. Linear ×8 ⇒ full mesh (78,960 cells /
   950,516 states) ≈ **20 GB** ≫ 7.75 GiB Docker VM / 16 GiB host.
   Full-size runs OOM: **EXIT=137**, cgroup `oom_kill` counter +1,
   killed ~8 s into the first VJP.
5. **Reverse-machinery verification (coarse), all PASS:**
   `runColoring` (505 s first, 0.0 s cached, `dRdWColoring_1.bin`),
   `calcdRdWT(1, …)` PC = 387–413 s, saved `/tmp/stage3/probe_coarse/pc_rdm.bin`
   (frob 3.315895e+06); **PC diagonal == true operator diagonal**
   (ratio 1.000000 at 7 probe indices spanning 4.05e-6 … 4.99e3);
   state→function VJP **|vjp|₁ = 1.0 exactly** (area-weighted-mean
   property of `meanTOutlet`); generic state→residual VJP
   |y|₂ = 2.22e7 for |ψ|₂ = 3.47e2 (1/dt scale).
6. **BLOCKER #2 — DAFOAM's shell operator `A = dRdWᵀ` is singular in
   every T row (DAContrailFoam-specific).** Element-wise shell-vs-generic
   comparison on identical states/ψ (`logs/g5_dump_vjp.log`,
   `scripts/tmp_dump_vjp.py`, dumps `logs/dump_{shell,gen,psi}.npy`):

   | block (state-by-state, C=9870) | ‖shell‖₂ | ‖generic‖₂ | ‖diff‖₂ |
   |---|---|---|---|
   | U [0,29610) | 2.2607e6 | 2.2607e6 | **0** |
   | p [29610,39480) | 1.2217e3 | 1.2217e3 | **0** |
   | **T [39480,49350)** | **0.0** | **1.9081e5** | **1.9081e5** |
   | O2/CO2/H2O/nut/rest | — match exactly — | | **0** |

   Root cause: `DAResidualContrailFoam::updateIntermediateVariables`
   (`DAResidualContrailFoam.C:376–380`) runs `he_ = thermo_.he(p_,T_)`
   then **`thermo_.correct()`**, which reassigns `T` **after**
   `registerStateVariableInput4AD()` in
   `DASolver::initializeGlobalADTape4dRdWT()` (`DASolver.C:1492`) —
   the registered input node is superseded, so the reverse sweep returns
   exactly 0 for all T states. The **generic** path is unaffected (its
   input is the external `inputList`; correctness independently proven by
   the |vjp|₁ = 1.0 property). Consequences: GMRES on the shell has a
   hard residual floor (T-block ≈ 8% of the unknowns) and **any ψ
   from the shell path is wrong**. Upstream solvers don't hit this
   because `T` is not one of their states.
7. **TAPE INTERLEAVING TRAP (driver safety rule).** The codi global tape
   is a singleton shared by both paths. `calcJacTVecProduct`
   (`DASolver.C:1771`) ends with `globalADTape_.reset()` while
   `globalADTape4dRdWTInitialized` stays 1 → subsequent shell mults
   evaluate an **empty tape → return zeros → GMRES "converges" to
   1e-21 in 1 iteration with |sol| = 3.41e7 — a false pass**
   (`logs/g5_elemwise.log`). Safe pattern (what mphys does): shell mults
   occur **only inside `solveLinearEqn`**, which resets the flag after
   the solve so the next solve lazily re-records; never interleave
   `initializedRdWTMatrixFree()` → generic VJP → `solveLinearEqn`
   without re-initializing. The driver must follow this rule.
8. **BLOCKER #3 — no usable preconditioner.** Findings:
   - `DAResidualContrailFoam::calcPCMatWithFvMatrix` is a **fatal stub**
     ("preconditioner assembly is not implemented yet",
     `DAResidualContrailFoam.C:414`) — but this is exactly the PC the
     upstream unsteady path uses: `mphys_dafoam.py:1747–1749` refreshes
     it **every step** (`PCMatUpdateInterval=1`) via
     `DASolver.solver.calcPCMatWithFvMatrix` + `updateKSPPCMat`.
     Reference implementations to port: `DAResidualPimpleFoam.C:229`,
     `DAResidualRhoPimpleFoam.C:298`, `DAResidualPimpleDyMFoam.C:219`,
     `DAResidualInterFoam.C:265`. (The turbulence half already exists in
     `DASolver::calcPCMatWithFvMatrix`, `DASolver.C:~1231`, via
     `daTurb.getFvMatrixFields`.)
   - `solveAdjointFP` (fixedPoint method) is also unimplemented for this
     solver (base fatal, `DASolver.C:3711`; only `DAPimpleFoam` overrides)
     ⇒ **Krylov is the only option**.
   - Shell operator stalls with every PC tried (clean tape, reproducible
     bit-exact across two solves): ASM fill1/overlap1 → 345.24→344.86/300
     iters; ASM fill2/overlap3 → 344.86/300; Jacobi → 345.09/150;
     none → 321.97/150 (`logs/g5_solve_clean.log`, `g5_pc_diag*.log`).
   - **Corrected operator (python-shell wrapping the verified generic
     VJP) still does not converge without the fvm PC**
     (`logs/g5_ksp_generic.log`, `g5_ksp_generic2.log`,
     `scripts/tmp_ksp_generic{,2}.py`): python-shell Mat works, matvec =
     ~1.4 s at coarse; no-PC + ones-rhs 345→332.4/60 then floor; no-PC +
     random-rhs 345.24→344.98/200 (reason −3); ASM 1.90e7→1.34e7/200
     (left-preconditioned scale). ⇒ the missing **fvm PC is the
     prerequisite for any adjoint solve**, independent of the T-row bug.
   - `adjEqnSolMethod` in `make_options()` is still `"fixedPoint"`
     (unusable for this solver) — the real sweep must set `"Krylov"`;
     probe scripts override it per-run.
9. **`calcPCMatWithFvMatrix` cost note:** the FD-partial PC
   (`calcdRdWT`) costs ~400 s **per rebuild at coarse** — impossible per
   step ×960; the ported fvm PC is cheap (upstream runs it every step),
   and `PCMatPrecomputeInterval=100` remains available for the FD-partial
   variant.

#### DECISIONS TAKEN — 2026-10-06 (pre-registered BEFORE any valid AD number exists)

> Timestamp discipline: this block was written **before** the ADR sweep ran and
> before any dJ/dα value from the ADR reverse path was computed or inspected.
> At the time of writing, the only number labelled "AD" in the logs is the
> known-dead ADF garbage `4.98958142305383537e+30` (`logs/g4_adf.log`), which
> is not a valid AD derivative. Nothing below may be relaxed after the fact.

- **D-a = APPROVED (both fixes).** Port `calcPCMatWithFvMatrix` into
  `DAResidualContrailFoam` (templates `DAResidualPimpleFoam.C:229`,
  `DAResidualRhoPimpleFoam.C:298`; turbulence half already exists in
  `DASolver::calcPCMatWithFvMatrix`) **and** fix the shell T-registration
  ordering (`thermo_.correct()` at `DAResidualContrailFoam.C:377` reassigns `T`
  after `registerStateVariableInput4AD` in `DASolver.C:1492`). The
  zero-C++-changes convention is hereby waived for these two changes only.
  **Consequence: G2 (bitwise residual parity) MUST be re-run after the
  rebuild** — G1/G3 are unaffected. If G2 does not stay bitwise identical the
  rebuild is rejected.
- **D-b = OPTION A (coarse mesh).** G5 is re-benchmarked on the coarse
  9,870-cell case: the 8 FD doubles + G4b are re-run there and the ADR sweep
  runs there (fits in the measured ~4.8 GB). Rationale recorded in advance:
  resource-driven (20 GB needed vs 7.75 GiB cgroup / 16 GiB host,
  `EXIT=137` oom_kill measured) and **decided before any AD number exists ⇒
  not cherry-picking**. The full 78,960-cell FD matrix stays on file as the
  resource-constrained reference; its AD sweep is deferred to a ≥32 GB
  machine (option B) and is explicitly **not** part of this G5 verdict.
- **D-c = SNR interpretation + tolerance, PRE-REGISTERED HERE.**
  - The literal D3 SNR rule (`|J+−J−| ≤ 5√2·sigma_J`) fails at every h by
    ~74–100× (sigma_J 7.317205e-03 K, threshold 5.174046e-02 K,
    |ΔJ| ≤ 6.9750e-04, N_eff 2.9). It is a **sampling-noise
    statement about the FD differencing, not a correctness statement about the
    derivative**, and it is reported as **SNR = FAIL (literal rule)** in the
    gate table rather than silently dropped.
  - **Primary acceptance (strict, audit §9 literal):**
    `|dJ/dα|_AD − |dJ/dα|_FD| / |dJ/dα|_FD ≤ 1e-4`, evaluated against the
    **h = 0.005** central difference (the tightest h, and the one with the
    smallest truncation error).
  - **Secondary acceptance (clip-relaxed, pre-declared):**
    `≤ 1e-3`, to be reported alongside — and *only* alongside — the primary
    number, and documented as **resource/noise-qualified**: the window
    contains an active structural §7 clip (`Y.clamp_min`, species min = 0 in
    all cells every step per G4b) and the FD difference sits at
    ~1.3e-7 of J against an integration-noise floor of 7.3e-3 K.
  - Both numbers are always printed; a G5 PASS may be claimed **only** with an
    explicit statement of which rule it satisfied. If the primary rule fails
    and the secondary passes, the verdict line must read
    `G5 = PASS (secondary 1e-3, resource/noise-qualified)` — never a bare
    "G5 PASS".
  - Nothing in D-c changes R1–R4, G7 or the step-size-consistency gate; those
    remain hard requirements.

#### Pending decisions (RESOLVED 2026-10-06 — see block above; original text kept for the record)

- **D-a (C++ approval):** port `calcPCMatWithFvMatrix` for
  `DAResidualContrailFoam` (from the PimpleFoam template) **and** fix the
  shell T-registration ordering (register T after
  `updateIntermediateVariables`, or stop `thermo_.correct()` from
  reassigning T during recording). Breaks the zero-C++-changes
  convention; G1–G3 are unaffected, but **re-run G2 (bitwise residual
  parity) after any C++ edit** (cheap, ~minutes) to keep the evidence
  chain clean.
- **D-b (mesh/resource):** G5's full-mesh AD sweep needs ~20 GB.
  Options: (A) re-benchmark G5 on the coarse 9,870-cell case (re-run the
  8 FD doubles + G4b there; AD fits in ~4.8 GB; runtime dominated by
  100-step primal ~6 min + adjoint sweep; resource-driven, decided
  before any AD number exists ⇒ not cherry-picking), or (B) a ≥32 GB
  machine for the established full mesh (its FD side is already done).
- **D-c (SNR + tolerance):** decide the SNR interpretation (literal rule
  fails every h by ~74–100×) and, if using a relaxed acceptance, write
  the pre-registration **before** any valid AD number is seen: proposed =
  primary strict `|AD−FD|/|FD| ≤ 1e-4`, secondary clip-relaxed
  `≤ 1e-3` documented as resource/noise-qualified.

#### Evidence inventory (this session)

- Scripts (host `work/scripts/` = container `/workspace/scripts`; G4/G5
  set also copied to repo `d4_gate_scripts/`): `d4_alpha_setup.py`,
  `d4_g4_run.py`, `d4_g5_adr_reverse.py`, `d4_g5_analysis.py`
  (canonical analysis, usage in its docstring), plus diagnostics
  `tmp_dump_vjp.py` (element-wise shell-vs-generic + npy dumps),
  `tmp_matvec_elemwise.py`, `tmp_pc_diag{,2}.py`, `tmp_pc_check.py`,
  `tmp_solve_clean.py`, `tmp_ksp_probe.py`, `tmp_ksp_generic{,2}.py`,
  `tmp_vjp_value_check.py`, `tmp_res_vjp_check.py`,
  `tmp_matvec_check.py`, `tmp_analyze_dump.py`, `tmp_fix_phi.py`.
- Logs (host `work/logs/` = `/workspace/logs`): `g5_analysis.log`
  (**canonical gate table**), `g5_{j0a,j0b,p005,m005,p01,m01,p02,m02}
  .log`, `g5_g4b.log`, `g4_adf.log`, `g5_dump_vjp.log`,
  `g5_{elemwise,pc_check,pc_diag,pc_diag2,solve_clean,ksp_probe_coarse,
  ksp_generic,ksp_generic2,matvec_check,res_vjp_check,vjp_check,rev_*}
  .log`, `g5_rev_rss.log`.
- Cases (container-local `/tmp/stage3/`, lost if the container is
  recreated): FD/G4b set above; ADR probes `probe_rev100` (100 steps,
  timeStep writes), `probe_coarse` (9,870-cell mesh; holds
  `pc_rdm.bin`), `d4_g5_adr` (960 steps, timeStep/1 writes, rebuilt
  with the new setup script).
- Nothing new committed; working tree has the runbook + `d4_g3_replay.py`
  edits and the four newly copied `d4_gate_scripts/` files
  (commit only on explicit request).

#### Probe restart commands (host, zsh — quote everything)

```bash
# generic VJP vs shell element-wise dump (root-cause evidence re-run, ~3 min)
docker exec dafoam-dev bash --noprofile --norc -c 'cd /workspace && \
  D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python scripts/tmp_dump_vjp.py \
  /tmp/stage3/probe_coarse > /workspace/logs/g5_dump_vjp.log 2>&1; \
  echo "EXIT=$?" >> /workspace/logs/g5_dump_vjp.log'

# canonical G5 gate table (R1-R4 / SNR / acceptance), ~seconds
docker exec dafoam-dev bash --noprofile --norc -c 'cd /workspace && \
  D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python scripts/d4_g5_analysis.py \
  --logdir /workspace/logs > /workspace/logs/g5_analysis.log 2>&1; \
  echo "EXIT=$?" >> /workspace/logs/g5_analysis.log'

# clean-tape KSP convergence (fvm-PC prerequisite evidence), ~10 min
docker exec dafoam-dev bash --noprofile --norc -c 'cd /workspace && \
  D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python scripts/tmp_solve_clean.py \
  /tmp/stage3/probe_coarse > /workspace/logs/g5_solve_clean.log 2>&1; \
  echo "EXIT=$?" >> /workspace/logs/g5_solve_clean.log'
```

Diagnostics print a `CalculationTime=…` / RSS line per phase; OOM shows
as `EXIT=137` in the log tail. Rebuild any probe case with
`d4_alpha_setup.py --writeControl timeStep --writeInterval 1` if
`/tmp/stage3` was wiped.

### Session 2026-10-06 (later) — D-a implemented, PC campaign run, adjoint blocked on the shell's U block

> Resolved **D-a/D-b/D-c** (block above). D-a was executed; D-b=coarse was
> used for every measurement here. The adjoint is still not solved: the
> matrix-free shell operator `A = dRdWᵀ` fails GMRES under every
> preconditioner, and the cause has been narrowed to the **U (momentum)
> block of the tape**. Short-form handover with restart prompts:
> `DAContrailFoam_session_handover.md`.

#### D-a implementation — what shipped, what was reverted, what is proven

| fix | where | status |
|---|---|---|
| **1. T snapshot/restore** | `DAResidualContrailFoam::updateIntermediateVariables` (`DAResidualContrailFoam.C:366`) — snapshot `T_` (internal + patches) before `thermo_.correct()` and restore it after, so the reverse-AD input index registered in `registerStateVariableInput4AD` survives `hePsiThermo::calculate()`'s reassignment of `T` | **CORRECT — verified by an independent Python central-difference arbiter: T rows match AD = FD-matrix = reference to 1e-10…1e-12** (`logs/g5_fd_kcheck.log`) |
| **2. `calcPCMatWithFvMatrix` port** | `DAResidualContrailFoam.C:633` | **PROVEN HARMFUL — must be reported and reverted.** It never produced a usable PC (see below) |
| **3. `getFvMatrixFields`** | `DADynamicKEqn.{H,C}` (227) | shipped with fix 2; follows it |
| Rebuilds | 0 errors in all 3 modes (`work/scripts/d4_rebuild_dasolver.sh`) | — |
| **G2 bitwise parity re-run after the rebuild** | `d4_g2_residual_parity.py` + `d4_g2_compare.py` | **PASS** — `max_abs_diff=0`, `0 / 950516` differing, `norm2=5205369.2529319227`, `absmax=1400533.6289946034` |
| VJP dump re-run | `tmp_dump_vjp.py` | **PASS** — `rel2=0.000000e+00`, `rows shell==0 & diff big: count=0` (the all-zero T rows are gone) |

#### PC / Krylov campaign (all on `/tmp/stage3/probe_coarse`, 9,870 cells / 100 steps)

- Explicit PC matrices built once and cached in `/tmp/stage3/probe_coarse/`:
  `full_pc.bin` (458.4 s, nnz 28,395,843, ‖·‖_F 2.238065e+07),
  `pc_rdm.bin` (nnz 21,538,089, 3.315895e+06), `pc_rdm_fvm.bin`.
  Matrices **must** be created by `calcdRdWT(1, mat)` first (`MatSetSizes`),
  else SEGV.
- **ILU/LU factorization of these matrices OOMs (exit 137)** — do not retry
  (10 cores, ~7 GB cgroup, **no MPI ⇒ `PC_ASM` is a single subdomain =
  global ILU**).
- Row norms of `F`: 5.258e-02 … 3.304e+05; column norms 3.730e-02 … 4.109e+05;
  `F`'s diagonal matches `A`'s diagonal to ~0.5%.
- Scaling/equilibration **works for the explicit FD matrix, never for the
  shell** (raw `pc_rdm` 107–109 its; `row+colA` 10–12; `blockRowColA` 12).

**Controlled GMRES (identical RHS, seed 7)** — `logs/g5_control.log`,
`logs/g5_sigma.log`:

| operator + PC | trueRel (UNPRECONDITIONED norm) |
|---|---|
| shell + none | 0.99978 (120 its) |
| full_pc + none | 0.99725 |
| shell + pc_rdm | 0.99980 |
| **full_pc + pc_rdm** | **1.67e-05** |
| shell + diag(F) | 0.999 (120) |
| **diag(full_pc) (Jacobi)** | **2.20e-05** |

Jacobi — the cheapest possible PC — converges the FD matrix and does
nothing for the shell ⇒ **not a scaling problem**.
`computeExtremeSingularValues`: shell+none σmin 3.62e-01 (cond 1.79e+05),
full_pc+none σmin 2.44e-02 (2.67e+06), shell+pc_rdm 3.74e-03,
full_pc+pc_rdm 2.38e-05. **The shell is not singular in the Krylov space.**

#### Option 2 (approved sequence): build the PC from the AD-compatible side — **FAILED**

`logs/g5_pc_ad_side.log`, 150 its each, all reason −3:

| run | operator + PC | trueRel |
|---|---|---|
| R1 | shell + diag(F) | 0.9994 |
| R2 | row-scaled shell (`Mat.Type.PYTHON`) + colnorm | 0.9530 |
| R3 | row-scaled shell + pc_rdm | 1.0134 |
| R4 | row-scaled shell + diag·dr | 1.1018 |

Row/column equilibration of the shell does not help ⇒ **structural, not
scaling.** Gotchas: `Mat.Type.SHELL` + `setPythonContext` **SEGVs** (use
`MAT.Type.PYTHON`); `Mat.setValues` needs `int32` indices and fails on 1-D
arrays (build diagonals with `createAIJ(..., csr=(indptr32, indices32, vals))`);
`KSP` has no `getSingularValues`/`getResidualNorms` — use
`computeExtremeSingularValues()` / `getConvergenceHistory()`; DAFoam sets
`PC_RIGHT` + `KSP_NORM_UNPRECONDITIONED`, standalone tests must set
`ksp.setNormType(PETSc.KSP.NormType.UNPRECONDITIONED)` or they report false
convergence.

#### Option 1 (approved sequence): chase the k/U AD-vs-FD discrepancy — **three findings**

1. **The shell is not additive.** `||A(v1+v2) − A(v1) − A(v2)||/||·|| = 1.435e-05`
   for the shell vs **2.67e-16** for `full_pc` (`logs/g5_linearity.log`).
   It *is* deterministic, does not modify its input (L6=0), writes every
   output component (fresh/zeroed/reused/dirty output vectors identical,
   L4=0), is order-independent, `A(0)=0`, and is exactly degree-1
   homogeneous (scale 1e-6 → 3.14e-05, `logs/g5_linearity2.log`).
   **A homogeneous-but-non-additive map breaks Arnoldi/GMRES.**
2. **The defect is localized to the U output.** 6554→6804 of 29610 U
   components, cells 938–9869, across 892 runs
   (`logs/g5_linearity2/3.log`); defect/signal reaches 1e-02 locally while
   staying 1.4e-05 globally only because T dominates the norm. Seed-support
   probe: **k-only seeds alone produce `||A(v1)_U||_inf = 1.44e+06`** vs
   T-only 1.2e+04, p/phi ~1e-03 — and the k-seed case is *additive*
   (defect/signal 8.2e-13), i.e. a huge but linear contribution.
   `A(v1)_U` is **482× `F(v1)_U`** (1.4456e+06 vs 2.9969e+03, `logs/g5_u_defect.log`).
   Seed-block map (`tmp_shell_consistency.py`): `inf` entries where `F`
   has zero cross-coupling (CO2/H2O columns), `U` col `k` = 1.95e+02.
3. **Independent arbiter — `work/scripts/tmp_fd_u.py`, `tmp_fd_kcheck.py`**
   (central differences of `R(W)` via `getOFFields`/`updateOFFields`/
   `getResiduals`; `getResiduals` at `DASolver.C:1238` evaluates the same
   `R(W)` the tape records). Arbiter validated: `updateOFFields` U
   round-trip exact (1234.707717 in/out, 0 elsewhere) and the U–U diagonal
   agrees three ways (AD 1.520 / DAFoam-FD 1.494 / arbiter 1.500).
   - **T rows: AD = FD-matrix = arbiter to 1e-10…1e-12** → validates the
     method *and* fix 1.
   - **`∂kRes/∂U` is wrong on both AD and the DAFoam FD matrix**:
     AD 1.25e-05 (comp0) / **−2.893** (comp2) vs arbiter 2.26e-07 / 3.00e-10;
     the DAFoam FD matrix returns **the identical −1.629143e-03 for all
     three components** — the signature of coloring contamination. Meanwhile
     `∂kRes/∂k` diagonal matches (1.501848 vs 1.501644, 1.4e-04).
   - **`∂TRes/∂k`**: arbiter 1.455e-05 vs AD/FDmat ≈ 0.

#### Two open, must-fix items

- **(a) Tape-invalidation landmine.** Calling `getResiduals()` /
  `calcResiduals()` **between** shell matvecs makes the shell return
  **exactly `0.000000e+00`** for entries it returns nonzero for a moment
  earlier (`tmp_fd_u.py`, `logs/g5_fd_u.log`). Cause: the residual
  evaluation rewrites the registered fields while
  `globalADTape4dRdWTInitialized` stays `1`, so `evaluate()` walks a dead
  tape. Only `DASolver::solveLinearEqn` (`DASolver.C:1226`) resets that flag
  today; `calcJacTVecProduct` calls `globalADTape_.reset()` (`DASolver.C:1905`)
  with nothing re-arming it. **Any residual evaluation inside a Krylov loop
  silently zeroes the operator** → this is also the known false-convergence
  mode (1e-21 in 1 iteration, |sol|=3.41e7).
  *Fix:* set `globalADTape4dRdWTInitialized = 0` in
  `DASolver::calcResiduals`, `DASolver::updateStateBoundaryConditions` and
  `DASolver::updateOFFields`, so the next matvec re-records.
- **(b) `DADynamicKEqn` tape path audit.** `updateIntermediateVariables`
  → `correctNut()` runs *inside* the tape (via
  `updateStateBoundaryConditions`), and `Ck`/`Ce` contain
  `0.5*(mag(x)+x)` ReLU clipping (`DADynamicKEqn.C:44,71`),
  `KK.clamp_min(SMALL)` / `max(KK, Zero)` (`:69,312`), `pow(KK,1.5)`
  (`:65`) and a division by `filter_(magSqr(MM)) + VSMALL` (`:41`) whose
  regularizer is ~1e-300 → a near-zero `MM` gives catastrophic
  amplification in the reverse sweep. Every branch is fixed at record time
  so these cannot by themselves make the tape non-linear, but they are the
  prime suspects for the wild `∂kRes/∂U` column. The U residual path itself
  (`DAResidualContrailFoam.C:140–146`) looks structurally right:
  `URes_ = (UEqn & U_) + fvc::grad(p_)`, `UEqn.relax(1.0)`.

### Current state (2026-10-06 end of day)

- Gates: **G1 PASS, G2 PASS (re-run after the D-a rebuild, bitwise),
  G3 PASS**; **G4** mechanism + G4b DONE; **G5** FD side PASS (R1–R4, G7,
  step-size consistency), **AD side still not evaluable** — the sweep needs
  a converged adjoint solve and the shell operator fails GMRES under every
  tested PC; **G6** blocked on G5.
- **D-a/D-b/D-c resolved** (pre-registration block above; D-a executed,
  fix 2 proven harmful and pending revert). Blocker #3 of the 2026-10-05
  section and its `fixedPoint` note are superseded by the note at line 1114.
  **Still to do:** report `calcPCMatWithFvMatrix` as a negative result and
  revert it.
- Open items (a) tape invalidation and (b) dynamic-model audit above.
- **No "ADR support" claim may be made anywhere until G5 passes.**

### Current state (2026-10-12)

- Gates unchanged: **G1 PASS, G2 PASS (bitwise), G3 PASS, G4/G4b done, G5 FD side
  PASS (R1–R5)**; **G5 AD side not yet evaluated** — no gate file exists yet, so
  **no "ADR support" claim may be made**. G6 blocked on G5.
- Route-B Krylov reverse sweep works on the coarse window (R1 smoke PASS;
  `states_dmax=0`, `reason=2`, `trueRel` 1e-12…1e-14). The single-shot sweep was
  aborted at 19/100 (R4, `logs/g5_rev_krylov.log`, EXIT=143).
- The driver `d4_g5_adr_reverse.py` now has sign-off-approved checkpoint/resume
  (`D4_G5_CHUNK`/`D4_G5_RESUME`/`D4_G5_CKPT`/`D4_G5_OUT`). Validation C1/C2
  reproduced the uninterrupted REF bitwise (`BITWISE_MATCH`,
  `dJ/dalpha=-2.1281728087727861e-14`) — evidence `evidence_ckpt_val_9Oct2026/`.
- Chunked campaign on `/tmp/stage3/probe_coarse`: **PAUSED at 5/10 chunks =
  50/100 reverse steps** (user decision 2026-10-12), all `EXIT=0`; checkpoint
  `n_next=50` (md5 `2ad5e7a3150055b111236c7b68f26ca5`, preserved for resume);
  one log `logs/g5_rev_krylov_chunked.log` (zero `REV: dJ/dalpha=` lines, no
  gate file). **R6 deferred**: would FATAL on the incomplete log
  (`d4_g5_analysis.py:96–99`); chunks 6–10 + R6 resume only on explicit user
  request. Expected honest G5 outcome unchanged: coarse FD dJ/dalpha = 0.0
  exactly ⇒ primary/secondary ratio `inf` ⇒ **FAIL under the named rule**, and
  the D3 SNR literal rule **FAIL** — never a bare "G5 PASS".
- **Session state / next command: `RestartOpenCOde_MiMo_session_13Oct2026.md` §0**
  (prompts `dacontrailfoam_agent_prompt_sequence_13Oct2026.md`; live: P16-CLOSE
  evidence report, then P17-IMPL **gated on user approval**; deferred: C2 chunks
  6–10 → R6).
- 2026-10-12 (post-pause): R8 math-doc section applied
  (`contrailfoam_dafoam_math.tex` +120 lines); Prompt 11 parity audit delivered;
  approved 1-line inert-BC patch in `YEqnContrail.H` applied and validated
  (rebuild `d4-rebuild-dasolver-20261012-093158.log` SUCCEEDED; G2 re-run
  **PASS bitwise** `logs/g2_parity_12Oct2026.log`; primal `primalFail=0`
   J=208 exactly `logs/g4_run_12Oct2026.log`). **The paused G5 checkpoint/R3 FD
   baseline are pre-patch build — revert the patch or restart sweep+FD before
   resuming chunks 6–10.**
- 2026-10-12 (later): **Prompt 12 executed** (standalone-vs-DA primal
  regression, script-only; details in its own subsection below). Evidence
  `logs/stage3_p12_{da,of,cmp}_12Oct2026.log`, `logs/{da,of}_p12_times.txt`.
- 2026-10-12 (later): **Prompt 13 executed** (species residual
  observability; own subsection below) and **Part III closed by user
  decision**: Prompt 14 design delivered as the authoritative `meanTOutlet`
  spec (grounded in Phase D1/D2, this runbook's D2 sections remain the
  implementation authority), Prompt 15 satisfied by the as-built+validated
  implementation — no new code. Follow-ups (documented only): dt-weighted
  `timeOp`; restart recompute-from-t0 (required before any real-window
  adjoint use). **Part IV: user decision 2026-10-12 — proceed with
  design-only Prompts 16–18** (G5 FAIL = ill-posed window, not an
  implementation-bug finding; meaningful derivative window deferred to the
  integrated LES+PBE case; no-derivative/no-ADR claims binding).
  **Part IV Prompts 16–18 all delivered 2026-10-12 in chat (P16 moment
  transport Y-states/parity-first with Z identified; P17 split-coupling
  design + non-smooth inventory; P18 differentiability audit + S0–S4
  pre-ADR ladder) — design-only, zero solver files edited in Part IV.**
  User review 2026-10-12: D1 Y-states (ruling: moments are the 0th/1st
  of a distribution, dimensionally distinct by construction), D2 arbitrary
  nModes (PtrList residual refactor), D3 T3→T3′ (nonzero a-mode seed +
  subsaturated gas Sw ≤ 1+1e-6; standalone PBE inert via gates
  `aerosolMicrophysics.C:766/:1167/:946`). **Implementation approved:
  P16 only — edit plan/diffs, rebuild, tests T1–T4; stop before P17.**
  Optional R9.
- **2026-10-12 (evening): P16 IMPLEMENTED + rebuilt (3 modes SUCCEEDED).**
  8 files edited: `DAStateInfoContrailFoam.C` (moment state registration,
  `stateResConInfo_` 3-level connectivity for all 12×n modes),
  `createFieldsContrail.H` (moment creation, `READ_IF_PRESENT`/`AUTO_WRITE`,
  member storage), `DAContrailFoam.H/.C` (`momentFieldsPtr_`,
  `nMomentModes_`, include after `rho = thermo.rho()`), new
  `momentTransportContrail.H` (transport operator verbatim from standalone
  `solveTransportStep.H:234–311`: ddt(rho,M)+div(phi,M)−laplacian(muEff/Sc,M)
  == fvOptions, `relax()`, `mesh.solver("M{q}_{ph}")`, solve order
  M0_a,M1_a,M0_l,M1_l,M0_i,M1_i per mode), `createRefsContrail.H`,
  `DAResidualContrailFoam.C/.H` (momentNames_/momentRes_, ctor Res fields,
  calcResiduals loop + ×V normalization, clear, correctBoundaryConditions).
  Canonical order: `j*6 + ph*2 + q` → `Y_M{q}_{ph}_mode{j}`.
  `nAerosolModes` read via `mesh.time().controlDict()` (v2506 `fvMesh` has
  **no** `controlDict()` — first build failed on this, fixed both sites;
  rebuild `logs/d4-rebuild-dasolver-20261012-143924.log` FAILED →
  `logs/d4-rebuild-dasolver-20261012-150215.log` SUCCEEDED all 3 modes).
  **Post-implementation fix:** T2 first crash (SEGV, exit 59) was
  `momentRes_.set(momentRes_.size(), …)` on an empty PtrList
  (`UPtrList::set` does `ptrs_[i]=ptr` with no growth/bounds → silent SEGV);
  changed to `.append()`; rebuilt `d4-rebuild-dasolver-20261012-150215.log`.
  **Tests: T1 PASS** (pre-P16 dumps preserved as `g2_residuals_{orig,adr}_preP16.npy`;
  G2 orig+ADR rerun bitwise-identical 0/950516 vs pre-P16 AND vs each other,
  official `d4_g2_compare.py` PASS max elementwise rel 0; primal rerun
  `primalFail=0 J=2.08000000000000000e+02` exactly, `logs/g4_t1_12Oct2026.log`).
  **T2 PASS** (`/tmp/stage3/t2_zeroseed`, nAerosolModes 1):
  `primalFail=0`, J bitwise = T1 (`logs/g4_t2_12Oct2026.log`), all 6 moment
  fields `uniform 0` at final time, 100 solves each (residual 0/0/0-iter),
  178409 adjoint states = 119189 gas + 6×9870.
  **T3′ executed** (twin cases `t3_da`/`t3_of`, mode0 inlet seed
  vIn 1e10 (M0) / 1e-12 (M1), H2O ≡ 0 ⇒ Sw ≡ 0): standalone with
  aerosolActive/massCoupling/heatCoupling true ran 100 steps + 100 PBE steps
  EXIT=0 after a **case-dict dims fix** — `Y_M0_*` must be `[0 -3 0]` and
  `Y_M1_*` `[0 0 0]` to match the hardcoded `S_M*` dims
  (`aerosolMicrophysics.C:59/70`, `solvePBEStep.H:23–30` `+=` check); all
  shipped templates are gasphase-only so this never fired before. Compare
  (`stage3_primal_compare.py` extended with `moment_names()`):
  **H2O/CO2 exact 0 both sides ⇒ vaporSink ≡ 0 ✓**, O2 2.7e-15 OK,
  l/i moments exact 0 both sides ✓, times 101/101 AGREE, dts 100 steps
  uniqueΔt 1.25e-05 both; a-mode moments maxRel 2.34e-03 / relL2 3.09e-03
  (within the pre-existing P12 gas-baseline band: T 1.1e-03, U 3.3e-03,
  k/nut/alphat DIFF family unchanged); gas k-family same P12 signature.
  **Gotcha:** `--mode of` dumps read t=0 unless controlDict has
  `startFrom latestTime` (of_p12 had it; t3_of needed the same fix).
  Evidence `logs/stage3_t3_{da,of}_run.log`, `logs/t3_{da,of}.npz`,
  `logs/stage3_t3_of_dump.log`.
  **T4 PASS** (`work/scripts/d4_t4_audit.py` run/audit modes; case
  `/tmp/stage3/t4_audit` = t3_da copy, endTime 1.25e-4 = 10 steps, `0/V`
  from `postProcess -func writeCellVolumes`): run `logs/stage3_t4_run.log`
  EXIT=0, `primalFail=0`, 10 writes; audit `logs/stage3_t4_audit.log`
  **AUDIT PASS** — FINITE (0 nonfinite files), budget closure **1.86e-02**
  (advective upwind net flux × fvSolution equation relaxation α=0.7 for
  `"(Y_M.*)"`, per `momentEqn.relax()` with nOuterCorrectors=1; inlet flux
  uses the **written per-face codedFixedValue BC values** — only the 5
  jet-core faces carry `vIn=1e10`, summing all 329 inlet faces overestimates
  26×; `0/` has no `rho` file but internal m≡0 there ⇒ E₀=0), all 6
  last-step residuals OK (a-mode 3.6e-03 → 1.87e-07 ≤ tol, l/i exact 0).
  Scope reminder: **stop before P17** (gas-file edits need separate approval).

### Prompt 12 — standalone-vs-DA primal regression (2026-10-12)

Script: `work/scripts/stage3_primal_compare.py` (synced to
`d4_gate_scripts/`), extended with `alphat` in `SCALARS`, a per-field
relative-L2 column, `--mode times` (case output-time directories) and
`--mode dts` (parse `Time =` lines from a solver log: step count + unique
deltaT values). No C++ edits.

Cases: `da_p12` (copy of `da_long`) and `of_p12` (copy of `of_long`) — short
copied PBE-disabled twins with `endTime 0.002`, `writeInterval 0.002`,
`adjustTimeStep yes` (initial `deltaT 1e-5`). DA run through
`d4_orig_env.sh` (post-patch build, `primalFail=0`); standalone
`contrailFoam` under the v2506 env with the cassandra lib dir prepended.

Time-step sequence (both solvers): **48 adaptive steps to t=0.002, step times
bit-identical between DA and OF (0 mismatched `Time =` lines)**; unique dt
values 1.1976e-05 … 4.9215e-05 (26 distinct). Output times: `[0, 0.002]` on
both sides, `maxAbsDiff = 0` → AGREE.

Field comparison at matched t=0.002 (DA vs standalone reference; default
`rtol 1e-6`, **no loosened tolerances**):

| field  | maxAbsDiff  | maxRelDiff | relL2     | verdict under 1e-6 |
|--------|------------:|-----------:|----------:|:--:|
| p      | 1.081e+00   | 6.603e-05  | 1.771e-06 | DIFF |
| T      | 3.757e-01   | 1.167e-03  | 2.724e-05 | DIFF |
| O2     | 1.832e-15   | 7.896e-15  | 1.613e-15 | OK |
| CO2    | 0           | 0          | 0         | OK (identically zero both sides) |
| H2O    | 0           | 0          | 0         | OK (identically zero both sides) |
| k      | 1.300e+01   | 1.957e-01  | 1.760e-01 | DIFF |
| nut    | 1.329e-02   | 1.206e+00  | 8.548e-01 | DIFF |
| rho    | 2.884e-04   | 1.063e-03  | 1.958e-05 | DIFF |
| alphat | 3.600e-03   | 1.206e+00  | 8.940e-01 | DIFF |
| U      | 4.005e-01   | 3.820e-03  | 2.130e-03 | DIFF |
| k/TKE  | 4.834e+00   | 1.514e-01  | 1.514e-01 | DIFF |
| k/TKEsum | 4.336e+03 | 3.719e-03  | 3.719e-03 | DIFF |

**STAGE3 RESULT: FAIL** at the default tolerance. Interpretation (consistent
with Phase C): the transported/thermodynamic fields track tightly (p relL2
1.8e-06, T 2.7e-05, rho 2.0e-05, U 2.1e-03) and O2 is machine-identical,
while the dynamic-KEqn chain k → nut → alphat carries the known FP-level
k-source seed amplified by the chaotic Germano procedure (Phase C step-3
gates: k 1.35e-02 / nut 1.88 at step 3; here relL2 k 0.18, nut/alphat ~0.85
at step 48). CO2/H2O are identically zero in this 0.002 s window on both
sides — their trivial equality is exactly why Prompt 13's species-residual
perturbation test is needed.

### Prompt 13 — species residual observability (2026-10-12)

Question: are `O2Res`/`CO2Res`/`H2ORes` genuinely evaluated, or trivially
zero because the reference fields are uniform? Test (no solver edits,
G2 `getResiduals` machinery, original mode): four `setFields`
`sphereToCell` interior perturbations (origin `(0 0 0.7)`, radius `0.1`,
**16880/280000 cells**) on copies of `da_long` (`/tmp/stage3/p13_*`,
reference untouched) + one unperturbed copy; script
`work/scripts/d4_p13_species_residuals.py` (synced to `d4_gate_scripts/`).

**Two empirical gotchas recorded (do not trust the init print):**

1. The concatenated state-vector order is
   `U(3N) p(N) T(N) O2(N) CO2(N) H2O(N) k(N) phi(Nf)` — the DASolver init
   print "Adjoint States: (U CO2 k O2 phi p T H2O)" lists a DIFFERENT
   order; slicing by the print is wrong (v1 of the script failed marker
   validation exactly this way; evidence: `forensic2_p13_*.npy` full-state
   dumps).
2. Species states are **normalized on read** (`Y -> Y / Σ(all Y)`, inert N2
   carries the remainder): a sphere injection `dY` over base `Y0` reaches
   the states as `Y/(1+Y-Y0)` (e.g. file 0.234 → state
   0.23353293413173654). Also `0/k` is uniform **0.00015** (the
   `initState` print's k=0.098 is a boundary/model value, not the field).

**Results (residual block norm2; all five runs `EXIT=0`, `MARKER_OK`,
16880/16880 marker cells in the correct block):**

| run | perturbation | O2Res norm2 | CO2Res norm2 | H2ORes norm2 |
|---|---|---:|---:|---:|
| base | none (uniform species) | 9.26e-16 | **0 exactly** | **0 exactly** |
| o2 | O2 +2e-3 (file 0.234) | **6.12e-07** | 0 exactly | 0 exactly |
| co2 | CO2 +1.5e-3 | 1.17e-07 | **5.89e-07** | 0 exactly |
| co2s | CO2 +1.5e-4 (10× smaller) | 1.17e-08 | **5.90e-08** | 0 exactly |
| h2o | H2O +7e-4 | 8.43e-08 | 0 exactly | **2.75e-07** |

Verdict: **species residuals are genuinely evaluated.** (a) Zero — exactly
or to machine level — when the species field is uniform (base row); (b)
nonzero only when the corresponding species is perturbed, with the
untargeted species' residuals staying exactly zero (isolation: CO2/H2O
residuals 0 in o2, H2O 0 in co2, CO2 0 in h2o); (c) graded linear response:
10× smaller CO2 amplitude → 9.99× smaller CO2Res norm2
(5.89e-07 → 5.90e-08); (d) residual support matches the sphere
(CO2 nnz 16878 ≈ 16880 cells). The small O2Res response to CO2/H2O
perturbations (1e-07…1e-08) is real coupling through the same
normalization (O2 state = 0.232/(1+Δ) on sphere cells), not leakage.
Note for later adjoint work: species residual magnitudes (~1e-07) are
14 orders below T (~1e7) and are NOT in `normalizeResiduals`.

Evidence: `logs/stage3_p13_runs_12Oct2026.log` (v1 = wrong-order
learning run, EXIT=3 by design of marker check; v2 sections `=== P13v2`),
per-block `logs/p13_*_{O2,CO2,H2O,...}_states.npy`, full-state forensics
`logs/forensic2_p13_{base,co2}.npy`, cases `/tmp/stage3/p13_*`.

### Prompt 17 — PBE primal-only split coupling (2026-10-13)

Implementation (user-approved plan A1–A4; no commits):

- `solvePBEContrail.H` (new): verbatim port of CASSANDRA `solvePBEStep.H`
  semantics (saturation ratios → `resetSources` → `computeActivation` →
  `computeGrowth` → per-mode `Y_M* += dt*S_M*` + positivity clamps),
  included after `momentTransportContrail.H`, gated on `aerosolActive_`,
  with `### ENTER solvePBEContrail` marker. AD builds: the lib member,
  header and call are compiled out (`#if !defined(CODI_ADF) &&
  !defined(CODI_ADR)`); `aerosolActive=true` FatalErrors at runtime under
  ADR/ADF (no PBE adjoint exists anywhere).
- Storage restructure: the flat `momentFieldsPtr_` became six owning
  `PtrList`s (`Y_M{0,1}_{a,l,i}Ptr_`) feeding `setMomentFieldRefs`; the
  transport loop iterates the same canonical `j*6+ph*2+q` order, so
  solver-name/order are unchanged (bitwise-verified by T5).
- Gas coupling (flag-gated, DA defaults **false** vs CASSANDRA's true):
  `rhoEqn -= vaporSink` / H2O `YEqn -= vaporSink` / `hEqn += latentSource`
  as post-matrix `fvScalarMatrix` source injection (`if (flag)` branches,
  off-path bitwise identical to P16). `vaporSink`/`latentSource` are
  NO_READ+AUTO_WRITE (time-lagged: zero for the first step after
  restart); `Xv/pv/Sw/Si_local` READ_IF_PRESENT diagnostics;
  `F_act_max_` stays READ_IF_PRESENT inside the lib (ratchet survives
  restart). `aerosolTransportModel != nonInertial` now FatalErrors.
- Build: `src/adjoint/Make/options` adds the aerosolMicrophysics
  include + `-laerosolMicrophysics` **only when `WM_AD_MODE` is empty**
  (orig builds); AD libs have no DT_NEEDED on the double-only .so.
  `d4_orig_env.sh`/`d4_adr_env.sh` prepend the cassandra lib dir to
  `LD_LIBRARY_PATH` (the orig libDASolver.so is loaded in both envs).
  Rebuild: all three modes `SUCCEEDED` (`d4-rebuild-dasolver-20261013-082226.log`).
  If the container is recreated, `platforms/` (gitignored) must be
  rebuilt: source v2506 bashrc, `wmake libso src/aerosolMicrophysics`
  in `/workspace/src/cassandra`.
- Case requirement discovered: PBE-on DA cases need the standalone
  moment dims in `0/` (`Y_M0*` `[0 -3 0 0 0 0 0]`, `Y_M1*` `[0 0 0 0
  0 0 0]`); DA-native creation dims (`dimless`/`dimVolume`) FatalError
  at the PBE `+=` (dimension mismatch) — the T3′ dims rule now applies
  to DA runs too.

Validation (all `primalFail=0`, `EXIT=0`; harness
`scripts/d4_p17_fieldcmp.py`, `d4_p17_make_inert.py`, `d4_g4_run.py
--reduceIO {0,1}` new):

| test | what | result |
|---|---|---|
| **T5** | G2 residual dumps (orig + ADR) vs P16 baselines | **PASS** — 0/950516 differ, max elementwise rel 0, both modes; probe_coarse `J=2.08000000000000000e+02`; t2_zeroseed rerun `J=208`, moments `uniform 0` at t=0 and 0.00125, 0 PBE entries |
| **T8** | PBE on, gas coupling off, vs PBE off (`/tmp/stage3/t8_{off,on}`) | **PASS** — p/T/rho/U/O2/CO2/H2O/k/nut/alphat bitwise identical at t=0.00125 (0 differ), J exact; moments uniform 0 both sides (no activation in window: Sw_local ≡ 0) |
| **T6** | standalone/DA twins, coupling on (`/tmp/stage3/p17_{of,da}`) | **PASS within pre-registered band** — 100 steps × dt 1.25e-5, output times identical, 100 PBE steps both sides; a-mode moments maxRel 2.339e-03 / relL2 3.092e-03 (= T3′ band), T 1.06e-03, U 3.31e-03, p relL2 3.57e-07, O2 1.1e-14; k/nut/alphat DIFF (known Germano-chaos family); CO2/H2O trivially equal. Caveat: vaporSink/latentSource/F_act_max ≡ 0 — the case never activates in 1.25 ms, so T6/PBE sources are numerically inert here; coupling terms were active but zero |
| **T7** | restart at t=5e-4 (`p17_{da,of}_rst`, 60 steps) | **PASS** — restarted-DA vs restarted-OF reproduces the T6 band (a-mode 2.35e-03); restarted vs continuous DA: moments maxRel 4.57e-04, T 1.0e-04, U 5.2e-04 (restart mechanics, below cross-solver band); moments continue from disk (nonuniform at restart), `vaporSink`/`latentSource`/`F_act_max` read-back semantics verified (NO_READ reset / READ_IF_PRESENT restore, trivially 0 in this case family). ReduceIO DA cases lack N2/alphat/nut in written time dirs → restart needs `--reduceIO 0` (full write) for the prefix |

Scope reminders: no G5/R/chunk changes; `DAResidual` untouched (residual
scope stays PBE-off; derivative work with coupling ON is unsupported);
no PBE adjoint claimed; checkpoint `2ad5e7a3150055b111236c7b68f26ca5`
untouched. Nonzero-source coupling parity remains to be shown once a
humid case is runnable (follow-up: coarse serial twin of
`run/Contrail_NASA_PAL_LES_PBE_HS2`, T6b).

**T6b addendum (2026-10-13, same session) — nonzero-source coupling
parity: PASS.** Humid twins `/tmp/stage3/t6b_{of,da}` = T3′/T8 bases with
internal-field seed `YH2O=2e-4` (YH2O_sat≈5e-5 at 208 K ⇒ Sw≈4),
`YN2=0.7678`. First attempt showed DA-side sources ≡ 0 — cause was
**case-base, not solver**: `t6b_da` was copied from `t8_on`, whose mode0
moment inlet BCs (`codedFixedValue` radial inject) had been zeroed for
T8 (`vIn=0` vs standalone `1e10`/`1e-12`); activation requires an
existing particle population (`computeActivation` skips cells with
`M0a<=SMALL || M1a<=SMALL`), so no injection ⇒ no activation. After
restoring the BCs, both sides activate from the inlet (standalone
ACTDBG: Sw=1.06, Fact→1; vaporSink max 2.35e-10, latentSource max
6.6e-4, intM0l/intM0i>0). Caveat for future case construction: **T8-base
cases carry vIn=0 moment BCs — do not reuse them as PBE-active bases
without restoring the injection.** Comparison at t=0.00125:
gas/a-mode moments reproduce the T3′ bands exactly (T 1.06e-03, U
3.30e-03, p relL2 3.57e-07, H2O 2.58e-03, a-mode maxRel 2.33e-03);
activation-produced fields: l-mode maxRel 7.07e-02, i-mode 7.30e-03
(only ~20 of 9870 cells active; threshold nonlinearity amplifies the
gas band there); coupling sources bitwise identical in 9850/9870 cells,
maxRel 2.42e-02 in the 20 active cells (F_act_max 3.15e-07). Restart
leg (`t6b_{of,da}_rst`, truncate 5e-4 → 60-step restart, DA prefix with
`--reduceIO 0`): restarted-DA vs restarted-OF reproduces the same bands
(2.34e-03 / 7.08e-02 / 2.42e-02); standalone-continuous vs
standalone-restarted deltas (T 1.01e-04, U 5.1e-04, a-moment 4.3e-04,
vaporSink 1.29e-03) mirror the DA restart mechanics seen in T7.
Lag semantics: `vaporSink`/`latentSource` are `NO_READ`+`AUTO_WRITE` in
the **standalone too** (`createFields.H:129,145`) — the one-step-lag is
the shared CASSANDRA design and the DA port matches it exactly;
`F_act_max_mode0` restored nonuniform at restart start (ratchet
survives). Evidence: `logs/t6b_of_run.log`, `logs/t6b_da_run.log`,
`logs/t6b_field_compare.log`, `logs/t6b_{of,da}_prefix.log`,
`logs/t6b_*_rst*.log`, `logs/t6b_{rst_pair,of_cont_vs_rst}_compare.log`,
cases `/tmp/stage3/t6b_*`.

Evidence: `logs/t5_*.log`, `logs/t8_*.log`, `logs/t6_*.log`,
`logs/t7_*.log`, baselines `logs/g2_residuals_{orig,adr}_p16baseline.npy`,
cases `/tmp/stage3/{t8_off,t8_on,p17_of,p17_da,p17_of_rst,p17_da_rst}`.

### Prompt 17b — G5-v2 case-spec change and campaign relaunch (2026-10-13)

The v1 G5 window (coarse mesh, `J=meanTOutlet` outlet-patch mean,
100 steps/1.25 ms, alpha=jet velocity scale 96.4·alphaJet) is
**structurally degenerate**: the jet front travels 0.12 m in the window
vs 0.8–1.4 m to the outlet, initial T is uniform, so outlet mean T ≡
208.0 bitwise for every alpha ⇒ FD ≡ 0 exactly at every h and the
reverse AD ~1e-14; no campaign can mint anything but the rule-named FAIL
(the full-mesh FD 1.744e-2 was real only because that case ran 960 steps
≈ the 14.5 ms transit). User approved **option B (case-spec v2)**:
Lz 1.4→0.8 at same dz (n_z 30→17, dz 0.0471 vs 0.04667; 5593 cells,
−43%/step) and objective → **volume-mean T**. New case
`/tmp/stage3/probe_lz08`, full restart on the post-P16+P17 build (v1
checkpoint md5 `2ad5e7a…` and v1 FD set superseded, kept as artifacts).

Objective implementation (harness-only, no C++):
`d4_g4_run.py::_mean_t_outlet_function` + `d4_g5_adr_reverse.py` now set
`type=variableVolSum`, `source=boxToCell` (full-domain box), `varName=T`,
`multiplyVol=1`, `divByTotalVol=0`, `scale=4.458293374645151=1/Vtot`
(Vtot=0.2243010757630083 from checkMesh). Dict key kept `meanTOutlet` so
the canonical `d4_g5_analysis.py` regex is unchanged — in v2 logs the
label denotes volume-mean T. `divByTotalVol=1` was rejected after
observation: it divides by (1+ΣV) (fencepost,
`DAFunctionVariableVolSum.C:60`), scaling J by V/(1+V)≈0.184 (first
attempt J=38.1 instead of ≈208).

**Evidence (2026-10-13)**: FD set `logs/g5_lz08/g5_{j0a,j0b,p005,…}.log`
all primalFail=0/100 Time=: j0a=j0b bitwise
J=2.08011273699137462e+02; **dJ/dα=1.18085e-02 / 1.18084e-02 /
1.18084e-02** at h=0.005/0.01/0.02 (nonzero, 6-digit step-size
consistency — G5 evaluable for the first time). Coloring regenerated
(`probe_lz08/dRdWColoring_1.bin`+`.info`, 1350 colors, validated;
`runColoring()`; fresh cases need RECURSIVE `SHA1Digest` deletion to
trigger ADR coded-BC rebuilds). Reverse sweep
`logs/g5_lz08/g5_rev_krylov.log` + ckpt
`/workspace/logs/g5_lz08_rev.ckpt.npz`: **chunks 1–2 complete,
n_next=80, PARTIAL dJ/dα(20/100)=1.6545554033774723e-01** (nonzero as
designed). Chunk 3 interrupted by container stop (chunk-boundary
checkpoint; resume procedure in
`RestartOpenCOde_MiMo_session_14Oct2026.md` §4). ADR primal
J=2.0801109295222798e+02 vs double 2.08011273699137462e+02 (rel 8.7e-7,
recorded honestly; G2 residual parity remains bitwise per T5). R6 verdict
PENDING chunks 3–10. Gate rules unchanged (TOL_G5=1e-4, D-c secondary
1e-3, literal D3 SNR, rule-named only, no bare "G5 PASS"); R7 remains
locked on a documented PASS — now attainable.

Case-construction trap recorded in the T6b addendum above (T8-base
vIn=0 moment BCs) applies to any future PBE-active case cloning.

### Dual-growth observation and NILSS contingency record (2026-10-14)

Resumed G5-v2 reverse sweep (chunks 3–10, procedure per
`RestartOpenCOde_MiMo_session_14Oct2026.md` §4). Partial reverse
derivatives grow **×~250 per 10 backward steps**:
dJ/dα(10/100)=6.771904004215163e-04, (20/100)=1.6545554033774723e-01,
(30/100)=4.086430408876582e+01, (40/100)=1.0770795913047154e+04
(per-step gain ≈1.74, dual e-folding ≈23 μs). If growth persists to
step 1 the projected full-window value is ≈1e18 vs FD 1.18e-2 — a
primary D-c miss of ~20 orders, i.e. rule-named FAIL territory. R6
still judges the completed sweep under the unchanged pre-registered
rules (TOL_G5=1e-4 primary, 1e-3 secondary, literal D3 SNR, rule-named
only); no gate-script or tolerance changes are permitted because of
this observation.

**Diagnosis (binding for follow-on work)**: this is NOT poor Krylov
convergence — per-step solves run its=2–4, trueRel 1e-13…1e-15 on the
existing `adjEqnSolMethod=Krylov pc=asm scale=rowcol rtol=1e-12`
configuration (row-1 remedies, scaling/preconditioning, are already in
place and exhausted). The growth is in the dual state itself:
reverse-march linearized amplification (wave/BC adjoint behavior)
plus amplification of the documented ADR-vs-double primal path
mismatch (rel 8.7e-7 above). The FD set remains 6-digit step-size
consistent ⇒ the nonlinear α→J map is smooth; resolved-flow chaos is
NOT established, so shadowing is a contingency, not a default.

**Contingency — shadowing methods (recorded options; NOT implemented;
no LSS/NILSS/NILSAS support claim)**: if the conventional reverse
adjoint remains unusable for statistically-stationary time-averaged
sensitivities after the R6 verdict, the recorded fallbacks are
**tangent NILSS** and its adjoint counterpart **NILSAS**
(non-intrusive least-squares adjoint shadowing), per the separate
research sequence `dacontrailfoam_shadowing_prompt_sequence.md` (new
branch, e.g. `feature/contrailfoam-shadowing-design`; Python-only v1 —
no C++ until the interface-audit gate; fixed Δt, no adaptive stepping;
PBE off; single control `alphaJet`; objective volume-mean T with
**dt-weighted** averaging). Shared staged gates, in order:
(1) deterministic segment-boundary replay; (2) short-window (≤15-step)
product-vs-**same-build central FD** on the ADR path (inhomogeneous
tangent for NILSS, inhomogeneous adjoint for NILSAS; cross-build
AD-vs-double-FD comparisons are uninterpretable beyond ~15 steps at
the measured gain — the 8.7e-7 primal mismatch amplifies past
TOL_G5); (3) M-homogeneous basis + segment QR with kill criterion
**M ≈ 0 unstable dimensions ⇒ abandon shadowing** — short-window
conventional AD suffices in that case; (4) two-segment
proof-of-concept vs FD before any horizon extension. The cheap
experiment that gates both formulations (Stage A above): short-window
(≤15-step) conventional AD-vs-FD from the existing
`g5_lz08_rev.ckpt.npz` checkpoint — expected to verify the
linearization and relegate the long-window failure to dual
amplification. Stationary-regime use additionally requires the
deferred `dt-weighted timeOp` and restart-recompute-from-t0 items.
PBE-on derivatives and coupling-ON adjoints remain UNSUPPORTED
(unchanged).

**NILSAS specifically (endorsed DAFoam-native variant)**: NILSAS
propagates n homogeneous adjoint solutions + k inhomogeneous
(objective) adjoints per segment backward, with the same segment QR
and least-squares w(s) boundedness correction; sensitivities for all
m controls come from per-step dR/dα dot products. Cost scaling:
NILSAS ~ (n+k) solves per segment, independent of m; tangent
NILSS ~ (n+m), independent of k. For the current prototype (m=1,
k=1) the scaling is identical; NILSAS becomes decisively cheaper only
in the many-control design end-state. DAFoam-specific argument: the
per-step reverse machinery NILSAS needs (dRdWT formation, reverse
Krylov with `pc=asm scale=rowcol`, chunked checkpointing, objective
VJP) is exactly what the G5-v2 sweep validated at machine precision,
whereas the forward-product interface for tangents is not yet
audited; the dominant per-step cost (dRdWT formation, ~4.4 min/step)
is shared across all right-hand solves at that step, so the n
homogeneous adjoints add only Krylov solves (2–4 its each). The
G5-v2 sweep is precisely the n=0, no-shadowing member of the NILSAS
family — one inhomogeneous adjoint, zero homogeneous companions, no
boundary correction — which is why the dual accumulates window-long;
a completed 10-chunk explosion (rule-named R6 FAIL) does NOT
disqualify NILSAS — it is the failure mode NILSAS is designed to
correct — conditional on the Stage-A product gate passing. Measured
within-segment gain (~1.74/step) constrains segment length to ≤20–30
steps (within-segment amplification ≤1e8, safe in double precision).
Binding order: R6 verdict → Stage-A short-window adjoint-vs-FD (if
this FAILs, no shadowing formulation is credible until the
linearization is fixed; the explosion itself proves amplifying
directions exist, so the M≈0 kill path cannot trigger on this case
and n is expected small — acoustic/convective directions) →
unstable-dimension diagnostic → NILSAS or tangent NILSS PoC. The
offline algebra module must be written formulation-agnostically
(shared segment QR bookkeeping, parameterized least-squares
assembly) so neither choice is baked in; tangent NILSS remains the
cross-check and the fallback if the reverse products show defects at
Stage A.

**Early termination and gate status (2026-10-14, later same day;
user-directed)**: with the partial trajectory at 60/100 already
deviating ~1.6e15 in relative terms from FD and each remaining
backward chunk contributing the largest-magnitude terms (the dual is
largest at the earliest steps), the user directed early termination
rather than ~3.5 h of compute refining a projection already certain.
Chunk loop killed after chunk 6; chunk 7 (start n=40) terminated
(force-kill; no CPU). Complete partial trajectory
(`logs/g5_lz08/g5_rev_krylov.log`; ckpt
`/workspace/logs/g5_lz08_rev.ckpt.npz` at n_next=40, retained):
dJ/dα(10/100)=6.771904004215163e-04, (20/100)=1.6545554033774723e-01,
(30/100)=4.086430408876582e+01, (40/100)=1.0770795913047154e+04,
(50/100)=2.7949919362700307e+06, (60/100)=−1.8562977612582672e+13
(sign flip at chunk 6; magnitude jump ×~6.6e6 vs the earlier ×~250
per-chunk trend). FD reference: 1.18085e-02/1.18084e-02/1.18084e-02
at h=0.005/0.01/0.02. Canonical R6 was then invoked exactly per the
resume procedure (handover §4) and **could not mint a verdict**: the
gate exited `FileNotFoundError:
'/workspace/logs/g5_lz08/g4_adf.log'` (`d4_g5_analysis.py:91` — the
v1-era ADF primal log is loaded for G7/R bookkeeping and was never
produced in the v2 campaign), i.e. BEFORE the `--ad-rev`
completion-line check at `d4_g5_analysis.py:96-99`, which would
itself have FATALed since `REV: dJ/dalpha=` is absent from the
partial log (gate file `/workspace/logs/g5_adr_reverse.txt` correctly
not written). The gate script was NOT modified (binding rule).
**G5-v2 recorded as FAILED (early termination; no gate-minted
verdict obtainable on partial data by design)**: primary D-c
(|AD−FD|/|FD| ≤ 1e-4 vs h=0.005) is unreachable under any
empirically supported continuation of the measured growth; no "ADR
support" claim stands; R7 remains locked; PBE-on/coupling-ON
derivative scope unchanged (UNSUPPORTED). Per the contingency record
above, next action is Stage A: the short-window (≤15-step)
same-build AD-vs-FD experiment.

## Session 2026-10-19 (old-time reconstruction repair — implemented, built)

**Status words for this section: implemented, built. Validation results
(2026-10-20): G2/T1/T2/T3 all PASS locally — see the next section
"Session 2026-10-20". No ADR-support claim. G5/G6 remain pending.**

### Root cause (confirmed; binding for follow-on work)

The Stage-A reverse-sweep divergence (sign flip at n=11, blowup by n=7;
partial trajectory in `logs/g5_lz08/g5_rev_krylov.log`) is NOT chaos, NOT
an objective artifact, and NOT dead registration of the independent
old-time states. It is a **missing derived old-time dependency**:

- `calcdRdWOldTPsiAD(oldTimeLevel=1)` registers old-time p, T, U, phi,
  O2, CO2, H2O as AD inputs, but DAContrailFoam residuals also read
  derived old-time fields (`rho.oldTime` via fvm::ddt, `he.oldTime`,
  `psi.oldTime` via fvm::ddt(psi,p), `K.oldTime` via fvc::ddt(rho,K),
  and reconstructed N2).
- Those derived old-time storages were never reconstructed from the
  registered inputs. Their `.oldTime()` is a first-access shift-copy of
  the *current* field (GeometricField.C storeOldTimes/oldTime allocation),
  i.e. tape-inactive constants.
- Measured evidence (probe_stageA, 5593 cells, Euler):
  - T-group of `(dR/dWold)^T·ones`: **nz = 0/5593** at n=15,12,11,8,7
    (oldT has no residual pathway — T_old rows identically zero).
  - old-T finite difference: **exactly 0.0 bitwise**.
  - Controls: old-p FD = 7.2660408167e+12; current-T FD =
    3.6485756684e+13 (both nonzero — registration and plumbing work).
- The zero T-pathway plus stale rho/he/psi/K_old bias the psi-recursion
  in the reverse march, producing the n=11 flip and subsequent blowup.

`he(p,T)` exists as a multi-line overload at basicThermo.H:393–399;
heThermo.C:213–258 evaluates it through cellMixture/patchFaceMixture,
which read the **current** Y fields at call time — hence composition
must be temporarily mapped to old values during reconstruction.

### Repair design (authorized wholesale; 6-file scope)

Two default no-op virtuals on `DAResidual`
(`reconstructDerivedOldTimeFields(const label)`,
`restoreDerivedOldTimeFields()`), overridden only by
`DAResidualContrailFoam`. Hooked in `DASolver::calcdRdWOldTPsiAD`
(reconstruct after updateStateBoundaryConditions, before calcResiduals;
restore after assignStateGradient2Vec, before normalizeGradientVec —
tape already passive) and `DASolver::getResiduals` (same reconstruct
placement; restore right after calcResiduals).

DAContrailFoam reconstruction (level==1 only; FatalError otherwise —
stageA is Euler, level-2 never requested):
1. snapshot all current Y internal+boundary values;
2. snapshot pre-reconstruction oldTime contents of rho/he/psi/K/N2;
3. N2_old = 1 − O2_old − CO2_old − H2O_old, clamp_min(0) (in-place);
4. map every Y_i current ← Y_i.oldTime() so cellMixture/patchFaceMixture
   evaluate at the old composition;
5. he_old = thermo.he(p_old, T_old);
6. psi_old[i] = mixture.cellMixture(i).psi(p0,T0) (internal + boundary
   via patchFaceMixture) — no public psi(p,T) field API;
7. rho_old = p_old * psi_old (mirrors psiThermo::rho);
8. K_old = 0.5*magSqr(U_old);
9. restore Y currents bitwise;
10. after AD gradient extraction, restore the 5 derived oldTime snaps.

`DADynamicKEqn.C:249`: local rho for fvm::ddt(phase_,rho,k_) is now
copy-constructed from the mesh "rho" when compressible (preserves
field0Ptr_/oldTime history); the tmp-ctor path (which drops field0Ptr_)
is kept for incompressible. Value-neutral for no-op-base solvers.

### Changed files (uncommitted; commit only on explicit request)

- `src/adjoint/DAResidual/DAResidual.H` / `.C` — virtuals + no-op defaults
- `src/adjoint/DAResidual/DAResidualContrailFoam.H` / `.C` — override,
  mixturePtr_ (dynamic_cast to multiComponentMixture<contrailGasHThermoPhysics>),
  snapshot structs. NOTE: includes explicit specie/thermo headers rather
  than thermoPhysicsTypes.H (the latter pulls tabulatedTransport →
  nonUniformTableThermophysicalFunction.H, which is not on the adjoint
  Make/options lnInclude path; local typedef matches gasHThermoPhysics
  exactly).
- `src/adjoint/DASolver/DASolver.C` — hook call sites
- `src/adjoint/DAModel/DATurbulenceModel/DADynamicKEqn.C` — rho copy-ctor

Pre-existing uncommitted (NOT part of this repair; measured no-op or
env probes; kept): DAJacCon.C, DAPartDeriv.C, DAResidual.C
masterFunction BC-loop, DAStateInfoContrailFoam.C, untracked
d4_gate_scripts/d4_stageA_adr_primal.py.

### Build

`wmake -j 2` in `src/adjoint` under `D4_AD_MODE=ADR` succeeded
2026-10-19 15:45; `libDASolverADR.so` linked (12,029,032 bytes).

### Validation (Prompt 2; completed 2026-10-20 — see next section)

G2 parity (must stay bitwise after this rebuild); T1 opsgrp (T-group
nz>0 at n=15,12,11,8,7); T2 opsfd (oldT FD ≠ 0 and AD-vs-FD ≤ 1e-4;
oldp/curT controls unchanged); T3 invariance (current + registered
old-time states bitwise across one calcdRdWOldTPsiAD(1); derived
oldTimes restored); then T5 short-window sweep. Full commands in
`RestartOpenCOde_MiMo_session_20Oct2026.md` §3. Probe case
`/tmp/stage3/probe_stageA` is container-local and unchanged since the
16 Oct backup `work/backup/probe_stageA_16Oct2026_preVerdict.tar.gz`.

## Session 2026-10-20 — Old-time derived-field reconstruction diagnostic and repair (validation)

**Status words: implemented, built, locally validated (G2/T1/T2/T3).
No ADR-support claim. G5 not passed (FD side PASS, AD side still blocked
by the shell-Krylov stall, unchanged by this repair). G6 pending.
Level-2/BDF2 unsupported. Long-horizon adjoint NOT reclassified as
stable: T5 short-window sweep stopped early at n=8 with the dual
amplification signature (2026-10-20, see T5 section); long sweep gated.**

### Pre-fix evidence (2026-10-19; probe_stageA, 5593 cells, Euler, load point step 11)

- T-group of `(dR/dWold)^T·ones`: **nz = 0/5593, l2 = 0** at
  n = 15, 12, 11, 8, 7 (oldT had no residual pathway).
- old-T finite difference: **exactly 0.0 bitwise**.
- Controls (both nonzero — registration/plumbing work): old-p FD =
  7.2660408167e+12; current-T FD = 3.6485756684e+13.

### Root cause (confirmed; binding)

Derived old-time fields `rho.oldTime`, `he.oldTime`, `psi.oldTime`,
`K.oldTime` (plus reconstructed `N2.oldTime`) were never reconstructed
from the registered old-time independent states; their first-access
`storeOldTimes` shift-copy of the current field made them tape-inactive
constants, cutting the T pathway and biasing the reverse psi-recursion
(n=11 sign flip). Full analysis in the 2026-10-19 section above.

### Repair design scope (exact)

Level-1 Euler old-time reconstruction only (FatalError otherwise).
No `storeOldTime`, `setTime`, `thermo.correct`, driver, tolerance, or
physics-model change. Two default no-op virtuals on `DAResidual`
(`reconstructDerivedOldTimeFields`, `restoreDerivedOldTimeFields`),
overridden by `DAResidualContrailFoam`, hooked in
`DASolver::getResiduals` and `DASolver::calcdRdWOldTPsiAD`. Y currents
snapshotted/mapped/restored around `thermo.he(p0,T0)` and per-mixture
`psi(p0,T0)`; `rho_old = p0*psi_old`; `K_old = 0.5*magSqr(U0)`;
`N2_old = 1 − O2_old − CO2_old − H2O_old` (clamped). Changed files
(detail in the 2026-10-19 section): `DAResidual.H/.C`,
`DAResidualContrailFoam.H/.C`, `DASolver.C`, `DADynamicKEqn.C`.
Build: `libDASolverADR.so`, 2026-10-19 15:45, 12,029,032 bytes.

### Validation results (2026-10-20; container dafoam-dev; all reruns after the repair rebuild)

| Check | Result | Key numbers | Log |
|---|---|---|---|
| G2 orig vs ADR residual parity | PASS | n=950516, norm2=5205369.2529319227, absmax=1400533.6289946034, **max_abs_diff=0, 0/950516** | `work/logs/g2_compare.log` |
| T1 old-T group flow (opsgrp) | PASS | T-group **nz=5593/5593** at n=15,12,11,8,7 (was 0/5593); n=11 total norm2 **7.7739678158e+06 → 4.0137300672e+10** | `work/logs/stageA/opsgrp_postfix.log` |
| T2 oldT finite difference (opsfd) | PASS | oldT FD **0.0 → −3.6484981481e+13** | `work/logs/stageA/opsfd_postfix.log` |
| T2 AD-vs-FD directional (opsdir) | PASS | fd=−3.6484981481e+13, ad=−3.6484944794e+13, **rel err=1.006e-6 ≤ 1e-4**; T-group nz=5593/5593, l2=2.3452012218e+09 | `work/logs/stageA/opsdir_postfix.log` |
| T2 controls | PASS w/ note | current-T FD unchanged (rel ~1.2e-8); **old-p FD changed 7.2660408167e+12 → 1.8297197191e+13** — expected, because the repair adds rho_old/he_old/psi_old pathways through p_old; recorded as a deviation from the pre-registered "unchanged" wording | `work/logs/stageA/opsfd_postfix.log` |
| T3 invariance across one calcdRdWOldTPsiAD(1) | PASS | residual recompute bitwise deterministic; state vector bitwise equal after AD call and after recompute; all 7 residual fields (URes,pRes,TRes,O2Res,CO2Res,H2ORes,kRes) bitwise equal on the unhooked path (no reconstruction leak); T-group nz=5593/5593, l2=2.3451553528e+09, norm2=4.0136099913e+10 | `work/logs/stageA/t3_invariance_postfix.log` |

Probe scripts: `work/scripts/d4_p3_opsgrp.py`, `d4_p3_opsfd.py`,
`d4_p3_opsdir.py` (new), `d4_p3_t3_invariance.py` (new).

### Diagnostic finding (pre-existing, orthogonal to the repair)

The M0→S residual flip seen when `read_states` is issued a second time
at the same `setTime` index is a **pre-existing `readStateVars`
first-touch oldTime artifact**, not a repair defect: for fields with no
pre-allocated oldTime (only `T` among the scalar states in this PISO
probe), the first level-1 read's assignment is lost — `T_0` keeps the
creation-time copy of T-current (4190 cells, ΔT ≤ 1.14 K) — while a
second identical `read_states` loads the disk values correctly
(`work/scripts/d4_p3_t0bisect.py`, log `work/logs/stageA/t0bisect3.log`).
Pre-fix runs used the same single-read path (the flip was invisible
because no second read was compared). AD and FD see identical T_old on
the production single-read path, so the T1/T2/T3 conclusions hold.
The repair's reconstruction only *reads* T_old.

### Fix #2 (2026-10-20): readStateVars oldTime pre-materialization — implemented, built, locally validated

Closes the diagnostic above (the only production-path defect found so
far in this track). Change is confined to
`work/src/dafoam/src/adjoint/DASolver/DASolver.C::readStateVars`
(a file-local template helper `preMaterializeOldTime` + six call
sites); no header, binding, driver, or physics change:

- level 1: call `state.oldTime()` twice before the disk assignment —
  the first call lazily allocates `field0` if missing (creation-time
  copy of current) and the second forces the initial `storeOldTimes`
  shift + `timeIndex_` sync, so the later
  `updateStateBoundaryConditions() → primitiveFieldRef() → storeOldTimes()`
  inside the same readStateVars cannot clobber the disk assignment;
- level 2: same two parent calls plus one `state.oldTime().oldTime()`
  to materialize `field00`;
- applied in all five loops (volVectorStates, volScalarStates,
  modelStates, surfaceScalarStates inside the existing
  `nOldTimes >= oldTimeLevel` guard, and both type branches of
  additionalOldTime); level-0 reads unchanged.

Rebuild: `d4_rebuild_dasolver.sh` (orig+ADR+ADF, one tree) SUCCEEDED
2026-10-20 10:19:09 UTC, log
`work/logs/d4-rebuild-dasolver-20261020-101003.log`.

Post-fix validation (2026-10-20, all after this rebuild):

| Check | Result | Key numbers | Log |
|---|---|---|---|
| V1 single-read disk equality | PASS | L1 `T_0` sum = 1.1634832059594523e+06 (disk; was T-current 1.1634955261911415e+06), L1b `dT0 ndiff=0` (first read already correct, second read bitwise no-op) | `work/logs/stageA/t0bisect_fix.log` |
| V2 clobber resistance | PASS | `T_0` unchanged through L1b, L2 and `updateStateBoundaryConditions` (`dT0 ndiff=0` each) | `work/logs/stageA/t0bisect_fix.log` |
| V3 idempotency / flip eliminated | PASS | `A1_vs_A2 ndiff=0`, **`A2_vs_B1 ndiff=0`** (the M0→S flip is gone), `B1_vs_B2 ndiff=0`; A1=B1 total sum 2.8647640937409945e+07 bitwise | `work/logs/stageA/evalflip_fix.log` |
| G2 regression | PASS | max_abs_diff=0, 0/950516; norm2=5205369.2529319227, absmax=1400533.6289946034 — identical to pre-fix baseline | `work/logs/g2_compare_postfix.log` |
| T1 regression | PASS | T-group nz=5593/5593 at n=15,12,11,8,7; n=11 norm2=4.0137300672e+10 (unchanged vs pre-fix) | `work/logs/stageA/opsgrp_fix.log` |
| T2 regression | PASS | oldT fd=−3.6484981481e+13, oldp fd=1.8297197191e+13, curT fd=3.6485756243e+13 (all unchanged); ad=−3.6484944794e+13, rel err=1.005550e-06 ≤ 1e-4 | `work/logs/stageA/opsfd_fix.log`, `opsdir_fix.log` |
| T3 regression | PASS | det/cur/res bitwise; T-group nz=5593/5593, l2=2.3452012218e+09, norm2=4.0137300672e+10 | `work/logs/stageA/t3_invariance_fix.log` |

Re-baselining notes (honest deltas vs the 2026-10-20 repair table
above): T3's grd norm2 moves 4.0136099913e+10 → 4.0137300672e+10 and
T-group l2 moves 2.3451553528e+09 → 2.3452012218e+09 (~2e-5 relative)
because probe loads now feed disk T_old into the reconstruction instead
of the T-current shift-copy; post-fix T3 and T1 n=11 now agree
bitwise-identical (both norm2=4.0137300672e+10, both
l2=2.3452012218e+09), whereas pre-fix they disagreed slightly —
cross-probe consistency is a new PASS signal. T2 fd/ad values and G2
are bitwise unchanged. Side fix: `d4_p3_evalflip.py` dropped `N2_0`
from its diagnostic dump list (pre-existing script bug — N2 has no
registered oldTime, and the FOAM FatalError abort bypasses the script's
try/except; every pre-fix evalflip run died the same way after `K_0`).

### T5 short-window reverse sweep (2026-10-20 — stopped early, user-directed; NOT PASS)

Setup: full 15-step probe_stageA window, reverse driver
`d4_g5_adr_reverse.py` (unmodified) in `D4_G5_CHUNK=5` sessions with
checkpoint/resume, `D4_G5_OUT=/workspace/logs/stageA/t5`, route-B
Krylov (asm/rowcol/rtol=1e-12/truetol=1e-8), post fix #2 build.

- **Session 1 (n=15→11, 8153.7s): CLEAN.** All 5 Krylov solves
  converged (trueRel ≤ 3.6e-11); per-step dJ_step all one sign,
  smooth ×1.5–2.2 growth:
  n=15 +1.4986403061035161e-05, n=14 +3.0306845931550378e-05,
  n=13 +4.5866081874762982e-05, n=12 +6.1558097416474527e-05,
  n=11 **+7.7335960191645829e-05** — the pre-repair n=11 sign flip
  (fullfix2: −9.62e-03, opposite sign) is gone in the actual
  recursion. Partial dJ/dalpha(5 of 15)=0.00023005338847546886;
  checkpoint n_next=10 saved (`t5/rev.ckpt.npz`).
- **Session 2 (resume n=10): instability resumes at n=8.**
  n=10 +3.1350669858973067e-03 (its=4, trueRel=4.2e-12),
  n=9 +7.4105986128680081e-03, then
  n=8 **dRdXTPsi=+1.2152623990426934** — sign reversal vs the
  n=15…9 pattern **and ×164 magnitude jump** in one step
  (partial_total flips to −1.2044866800554526). Same dual
  amplification signature as the pre-fix long-window runs
  (fullfix2 had exploded terms by n=7: 122.46). User-directed stop
  after observing n=8; process killed mid n=7 assembly; session-1
  checkpoint retained. Logs: `work/logs/stageA/t5_rev_s1.log`,
  `t5_rev_s2.log`, `t5/g5_adr_reverse_partial.txt`.

**Verdict: T5 NOT PASS (stopped; outcome anticipated).** The
reconstruction repair + fix #2 restored the old-time T pathway and
removed the n=11 flip in the early reverse steps, but they do NOT
cure the reverse-recursion dual amplification: at n≈8 the terms grow
×10² per step and flip sign, reproducing the pre-fix long-window
failure pattern. Long-horizon adjoint remains NOT reclassified as
stable; G5 AD-side remains outstanding; no ADR-support claim. The
growth now occurring with a fully live T pathway is consistent with
genuine amplifying directions (the documented basis for the
Stage-A short-window AD-vs-FD experiment and the shadowing
formulation contingency) rather than with the fixed I/O defects.

### Limitations remaining

- Level-2 / BDF2 old-time reconstruction not implemented (FatalError).
- Long-horizon adjoint not yet reclassified as stable: T5 stopped at
  n=8 with the dual-amplification signature (see T5 section above);
  the long reverse sweep remains gated.
- G5 remains open (AD-side blocked by the matrix-free shell stall);
  G6 pending. Do not claim ADR support; do not claim G5 passed.

## Session 2026-10-21 — Six-step protocol Step 1: short fixed-horizon FD anchor (study)

**Status words: study; FD anchor locally validated (h-consistency),
AD-vs-FD measured. No ADR-support claim. G5/G6 pending; the long-horizon
adjoint is NOT reclassified (T5 verdict stands). Nothing committed.**

Context: after T5 (NOT PASS, 2026-10-20) the user selected the
pre-registered six-step adjoint-decision protocol; Step 1 = an FD anchor per
horizon H plus one truncated reverse run per H **using the same per-step
weighting**. Protocol text: `DAContrailFoam_adjoint_decision_protocol.md`.

### Method (all new study scripts; no gate/driver/OpenFOAM/tolerance edit)

- `work/scripts/d4_s1_setup_window.py` — builds `probe_stageA_h5` /
  `probe_stageA_h7` as copies of the base case with `startTime` moved to
  `t = (15 − H)·δt`, so each FD run advances exactly the last H steps of the
  base sweep from **frozen disk states** (oldTime levels 0/1/2 verified
  present: 0.000125/0.0001125/0.0001 for H=5; 0.0001/8.75e-05/7.5e-05 for
  H=7). Frozen start = the same map the truncated reverse differentiates
  (its ψ recursion begins with zero incoming adjoint at the window start).
- Canonical base refresh first: `d4_stageA_adr_primal.py --h 0
  --reduceIO 0` → `logs/stageA/s1_base.log`, `J = 208.001460138517615`
  (matches the reverse driver's `J(ADR primal) = 208.00146013851761`);
  its per-step `meanTOutlet` samples are the fidelity reference.
- **Weighting identity (verified, not assumed):** the time-op window end
  index is the *absolute* final index (`listFinalIndex =
  primalFinalTimeIndex_ − 1`) with `iStart = 0`, so a window run's
  `getTimeOpFuncVal` is already `(1/15)·Σ(window samples)` — identical to
  `getdFScaling = 0.0666667 = 1/15` used at every reverse step. Check:
  `J0 × 15 = 1040.0119070126871` vs `Σ X_window = 1040.0119070126873`.
  ⇒ no rescaling is applied anywhere; FD and AD are compared as printed.
- FD leg: 9-run h-sweep `h ∈ {0, ±0.0025, ±0.005, ±0.01, ±0.02}` per H via
  `d4_stageA_adr_primal.py` (unmodified), driver
  `work/scripts/d4_s1_run_fd.sh`, SHA1Digest deleted before each run,
  sequential (≤2 jobs rule).
- AD leg: `D4_G5_STEPS=H` on the base case, fresh
  `D4_G5_OUT=logs/stageA/s1_h{5,7}`. **H=5 reuses T5 session 1**
  (user decision 2026-10-21): that run *is* the 5-step truncated sweep
  (fresh start at n=15, CHUNK stopped after n=11, REFRESH=1 per-step
  assembly, `dFScaling=1/15`); its n=15 term was bitwise reproduced by
  today's H=7 run. **H=7 executed today** → `logs/stageA/s1_rev_h7.log`,
  `s1_h7/g5_adr_reverse_partial.txt`.
- Analysis: `work/scripts/d4_s1_analysis.py` (25% rule on consecutive h,
  reference FD = h=0.005 central per D-c pre-registration, both tolerances
  printed, trajectory fidelity window-vs-base).

### Results

FD central differences (uniform taper, weight 1/15 per step):

| H | fd h=0.0025 | **fd h=0.005** | fd h=0.01 | fd h=0.02 | 25% rule |
|---|---|---|---|---|---|
| 5 | 1.3170603381240653e-04 | **1.3170437256349032e-04** | 1.3170457293654181e-04 | 1.3170533570416865e-04 | PASS (max rel 1.26e-05) |
| 7 | 2.9129453196219401e-04 | **2.9128943594969314e-04** | 2.9126475808993746e-04 | 2.9526836264892609e-04 | PASS (max rel 1.375e-02) |

H-wise Step-1 acceptance:

| H | FD h-consistency (25% rule) | FD truth (h=0.005) | AD (truncated, 1/15) | \|AD−FD\|/\|FD\| | 1e-4 | 1e-3 (D-c) |
|---|---|---|---|---|---|---|
| 5 | **PASS** | 1.3170437256349032e-04 | 2.3005338847546886e-04 (T5 s1) | **7.467407e-01** | FAIL | FAIL |
| 7 | **PASS** | 2.9128943594969314e-04 | 1.0758752333293823e-02 (s1_h7) | **3.593492e+01** | FAIL | FAIL |

Supporting checks: trajectory fidelity window h=0 vs base on the same
absolute steps `max|dX| = 2.118e-04`, `max rel = 1.018e-06` (both H);
all 18 FD runs `primalFail=0`; weighting check
`J0×15 = 1456.0150476361898` vs `Σ X_window = 1456.0150476361896` (H=7).
AD-side repeatability: the H=7 run reproduced T5 session 1 **bitwise**
through n=11 (`partial_total = 2.3005338847546886e-04` at n=11, per-step
`dJ_step` identical at n=15,14,13,12,11; `dFdX_s = 0` everywhere).

### Verdict (final, Step 1)

- **FD anchor PASS at both horizons** (25% rule holds; h-consistency
  1e-5–1e-6 at H=5, ≤1.4% at H=7; all FD derivatives positive and
  well-scaled: `1.317e-04 → 2.913e-04` from H=5 to H=7).
- **AD-vs-FD FAIL at both horizons**, and the failure *grows* with the
  horizon: `|AD−FD|/|FD| = 7.47e-01 (H=5)` → `3.59e+01 (H=7)` — i.e. the
  truncated reverse over-predicts by 1.75× at H=5 and 36.9× at H=7.
- Root-cause signature visible in the H=7 term series: the window terms
  `dJ_step` are `1.499e-05, 3.031e-05, 4.587e-05, 6.156e-05, 7.734e-05`
  (n=15→11, growth ~1.5×/step, benign) then jump **×21 to `3.130e-03`
  at n=10** and ×2.4 to `7.398e-03` at n=9`. The dual amplification
  therefore begins *inside* the nominally clean window (n=10, i.e. at
  t = 1.125e-04 going backwards), not only beyond it as assumed from T5 —
  even the H=5 AD value is already 75% high.
- Both pre-registered Step-1 gates (FD h-consistency, `|AD−FD| ≤ 1e-4`;
  D-c secondary `≤1e-3`) are reported as implemented; the acceptance is
  **Step 1 = FD anchor established, AD reference NOT established**.
  Consequence per protocol: Step 5's "two consecutive H" requirement is
  already unsatisfiable as things stand, so Steps 2 (taper) and 3
  (Tikhonov/TSVD) must demonstrate a correctable bias, otherwise Step 6
  (branch A NILSS/NILSAS or branch B frozen-closure mean) triggers.
- No reclassification of G5, G6 or the long-horizon adjoint follows from
  this session (T5 verdict stands).

### Artifacts

| path | role |
|---|---|
| `work/scripts/d4_s1_{setup_window.py,run_fd.sh,analysis.py}` | new study scripts only |
| `work/logs/stageA/s1_base.log` | canonical base refresh (reduceIO=0) |
| `work/logs/stageA/s1_fd_h{5,7}_<h>.log` | 18 FD runs |
| `work/logs/stageA/s1_rev_h7.log`, `s1_h7/` | H=7 truncated reverse |
| `work/logs/stageA/t5/g5_adr_reverse_partial.txt` | H=5 AD (T5 session 1, reused) |
| container `/tmp/stage3/probe_stageA_h{5,7}` | window cases (container-local) |

### Limitations

- The window restart reproduces the base trajectory only to ~1e-6 relative
  (objective samples) — a caveat when comparing at 1e-4, though it is three
  orders below the 7.5e-01 gap measured.
- Step 1 says nothing about long-horizon stability, G5 or G6; the AD-side
  gate remains outstanding.

## Session 2026-10-21 (continued) — Step 2: tapered window study at H=7 (study, COMPLETE 2026-10-22)

**Status words: study; Step 2 COMPLETE and verdict recorded 2026-10-22:
same-sign gate PASS, AD CoV gate FAIL (47.9% > 5%) ⇒ **Step 2 FAIL →
Step 3** per the pre-registered failure handler (Step 2 not re-run or
redefined). FD side complete (session 2026-10-21); AD side: uniform +
hann complete in-session, halfcos killed by the host power-off at close
and **relaunched from scratch 2026-10-22, bitwise-verified, complete**.
No ADR-support claim; G5/G6 pending; nothing committed; no
gate/driver/OpenFOAM/tolerance edit (taper driver = new file, diff-audited:
75 changed lines, all marked S2; original `d4_g5_adr_reverse.py` byte-identical
to 15 Oct).**

Pre-registration lives in `DAContrailFoam_adjoint_decision_protocol.md`
("Step-2 pre-registration" block — formulas pinned by the user via the
question tool **before** any tapered number existed; gates: AD same sign,
AD CoV = pop.std/|mean| ≤ 5%; FD CoV = pre-registered control; per-variant
`|AD−FD|/|FD|` under D-c = informational).

### FD side (complete — computed offline, exact by linearity)

`J_c(±h) = (1/15)·Σ c_i·X_n(±h)` recombines the Step-1 ±h log samples; no
new primal was run. Script `d4_s2_taper_fd.py`, output
`logs/stageA/s2_taper_fd_h7.txt`. Uniform cross-check: recomputed vs
`RUN: J=` agrees to 1.6e-14 in J (4.9e-9 relative in the FD).

| variant | FD (h=0.005) | 25% rule |
|---|---|---|
| uniform (c≡1) | 2.9128943737077861e-04 | PASS |
| hann `[0,.25,.75,1,.75,.25,0]` | 1.2118754497691953e-04 | PASS |
| halfcos `[0,.0669873,.25,.5,.75,.9330127,1]` | 2.2305756672835741e-04 | PASS |

**FD cross-variant (control, pre-registered):** all positive;
`CoV = 3.299346e-01` (33%); hann vs uniform differ by 58%. Recorded *before*
any tapered AD number existed — note the implication: the *truths* are not
taper-invariant, so a perfect adjoint cannot satisfy a ≤5% cross-variant
CoV; the AD gate is evaluated as pre-registered and interpreted against this
control.

### AD side

| variant | AD (truncated, tapered seed, 1/15) | FD (h=0.005) | \|AD−FD\|/\|FD\| | 1e-4 | 1e-3 |
|---|---|---|---|---|---|
| uniform (Step-1 reuse) | 1.0758752333293823e-02 | 2.9128943737077861e-04 | 3.593492e+01 | FAIL | FAIL |
| hann | 2.5195638549802106e-03 | 1.2118754497691953e-04 | 1.979062e+01 | FAIL | FAIL |
| halfcos | 1.0042496779974576e-02 (relaunched 2026-10-22) | 2.2305756672835741e-04 | 4.402200e+01 | FAIL | FAIL |

Hann term series (`logs/stageA/s2_rev_hann.log`): n=15 term 0 (c=0, exact),
then `3.75e-06, 1.51e-05, 3.04e-05, 4.21e-05` (n=14→11, partial 9.13e-05),
then **×8.4 → `8.24e-04` cumulative at n=10** and `2.52e-03` at n=9.
⇒ tapering the window-start seed does **not** stop the amplification:
`ψ₉` inherits the amplified `ψ₁₀`, and `(dR/dα)ᵀψ₉` counts in full.

### Incident (recorded for the audit trail)

First hann attempt (launched 13:04) **died at step 15**: Hann `c=0` at the
sweep-start step ⇒ Krylov RHS identically zero ⇒ `reason=3 its=0
trueRel=inf`. Fix applied **only to the new study driver**
(`d4_s2_adr_reverse_taper.py`): exact `ψ=0` guard when `‖b‖₂ = 0` (skip
assemble+solve, print `REV: S2 zero RHS`); `x·1.0 = x` keeps uniform
bitwise-identical to Step 1. Verified: term n=15 = 0, sweep completed
8545.6 s. Original driver never modified; `diff -u` audit saved in-session.

### Session 2026-10-22 — halfcos relaunch, analysis, Step-2 verdict

**halfcos relaunch (kill verified first).** On session start the killed
run was confirmed dead exactly as expected: `grep` for
`REV: (PARTIAL dJ|SWEEP_DONE|DONE|FAIL|adjointFail)` on
`s2_rev_halfcos.log` → no match; `s2_halfcos/g5_adr_reverse_partial.txt`
absent; the preserved killed log
(`s2_rev_halfcos_partial_killed_at1742.log`, last state `REV: dRdWT:
1400 of 2302` mid step 13) remains the audit record of the partial
attempt. Relaunched from scratch with the verbatim §4 command
(prep: SHA1Digest delete; launch: `D4_AD_MODE=ADR D4_S2_TAPER=halfcos
D4_G5_STEPS=7 D4_G5_OUT=logs/stageA/s2_halfcos`, log `s2_rev_halfcos.log`
truncated by `>`).

**Bitwise repeatability gate (checked before letting it run out).** The
first three `dJ_step` terms and the step-13 cumulative matched the killed
run bitwise: `n=15 1.4986403061035161e-05`, `n=14 2.9302331758188485e-05`,
`n=13 4.1090376162714985e-05`, `partial_total(13) =
8.5379110981938629e-05`. Taper coefficients printed at start match the
pre-registered halfcos formula exactly (`n=9..15 → 0, 0.0669873, 0.25, 0.5,
0.75, 0.933013, 1`).

**Completion.** `REV: SWEEP_DONE elapsed=8909.6s`, `REV: PARTIAL
dJ/dalpha(7 of 15 steps)=0.010042496779974576`, `REV: DONE`; no
`adjointFail` in the log; result file `s2_halfcos/g5_adr_reverse_partial.txt`
carries `taper=halfcos`, `taperH=7`. Full term series
(`s2_rev_halfcos.log`): `1.499e-05, 2.930e-05, 4.109e-05, 4.919e-05,
5.350e-05` (n=15→11) then **×54.7 → `2.921e-03` at n=10** and ×2.37 →
`6.934e-03` at n=9 — the same in-window dual-amplification signature as
uniform (×54.7 here vs ×21 uniform, ×8.4 hann).

**Analysis (pre-registered command, saved).** `d4_s2_analysis.py --h 7`
against the three result files → `work/logs/stageA/s2_analysis_h7.txt`:

| variant | FD (h=0.005) | 25% | AD | \|AD−FD\|/\|FD\| | 1e-4 | 1e-3 |
|---|---|---|---|---|---|---|
| uniform | 2.9128943737077861e-04 | PASS | 1.0758752333293823e-02 | 3.593492e+01 | FAIL | FAIL |
| hann | 1.2118754497691953e-04 | PASS | 2.5195638549802106e-03 | 1.979062e+01 | FAIL | FAIL |
| halfcos | 2.2305756672835741e-04 | PASS | 1.0042496779974576e-02 | 4.402200e+01 | FAIL | FAIL |

Cross-variant: FD same-sign True, **FD control CoV = 3.299346e-01 (33%)**
(recorded 2026-10-21 before any AD taper number); AD same-sign True,
**AD CoV = 4.793989e-01 (47.9%)** (mean `7.7736043227495362e-03`, pop.std
`3.727e-03`).

### Verdict (final, Step 2)

- **Gate 1 (AD same sign across uniform/hann/halfcos): PASS** (all three
  positive).
- **Gate 2 (AD CoV = pop.std/|mean| ≤ 5%): FAIL — 47.9%.**
- ⇒ **Step 2 = FAIL → Step 3 (Tikhonov/TSVD at fixed H=7)** per the
  pre-registered failure handler; Step 2 is not re-run or redefined.
- Informational (per-variant D-c, printed together, never a bare PASS):
  all three variants FAIL `1e-4` primary and `1e-3` secondary, with
  `|AD−FD|/|FD| = 35.9× / 19.8× / 44.0×` — the taper changes the AD value
  by up to 10.7× (uniform→hann) but neither removes the amplification nor
  tracks the taper-dependent FD truth (FD control CoV 33% shows the truths
  themselves are not taper-invariant — interpretation caveat pinned before
  any AD taper number existed).
- Step-3 pre-registration (operator, norm, truncation rule, run set, gate,
  pinned FD truth, failure handler) written **before any Step-3 number
  exists** in `DAContrailFoam_adjoint_decision_protocol.md`,
  "Step-3 pre-registration".

### Artifacts

| path | role |
|---|---|
| `work/scripts/d4_s2_taper_fd.py` | offline tapered FD (new) |
| `work/scripts/d4_s2_adr_reverse_taper.py` | taper reverse driver (NEW file = copy + S2 blocks; `D4_S2_TAPER=uniform\|hann\|halfcos`) |
| `work/scripts/d4_s2_analysis.py` | Step-2 gate analysis |
| `work/logs/stageA/s2_taper_fd_h7.txt` | FD table + FD control CoV |
| `work/logs/stageA/s2_analysis_h7.txt` | Step-2 verdict output (2026-10-22) |
| `work/logs/stageA/s2_rev_hann.log`, `s2_hann/g5_adr_reverse_partial.txt` | hann AD complete |
| `work/logs/stageA/s2_rev_halfcos.log`, `s2_halfcos/g5_adr_reverse_partial.txt` | halfcos AD complete (2026-10-22 relaunch) |
| `work/logs/stageA/s2_rev_halfcos_partial_killed_at1742.log` | preserved killed partial attempt (audit) |
| container `/tmp/stage3/probe_stageA` | base case (untouched by Step 2) |

**Next actions: done — Step 3 executed 2026-10-22 (see next section).**

## Session 2026-10-22 (Step 3) — Krylov-TSVD threshold study: grid aborted, gate NOT EVALUATED, user decision → Step 4 (study)

### Method (new files only; `d4_g5_adr_reverse.py` / `d4_s2_*` / gates / OpenFOAM untouched)
- `work/scripts/d4_s3_tsvd_reverse.py` = S2 taper driver + S3 blocks (all
  marked `S3:`; audit diff vs S2: `work/logs/stageA/s3_vs_s2.diff`,
  185 lines / 6 hunks). Pinned: `D4_S3_TAU ∈ {1e-2,1e-4,1e-6,1e-8}`
  enforced at import (SystemExit); `solve_tsvd()` = two-pass MGS Arnoldi
  (m=1000, deflation `‖w‖<1e-12·‖rhs‖`), SVD of projected Hessenberg, keep
  `σ>τ·σ₁` strict, `ψ=Dc·V·y`; trueRel informational, fail always 0
  (pinned); result file gains `tau=`, `method=tsvd_krylov`, `m=1000`.
  Mid-session: `REV: S3DIAG n= g_keep_frac= sigma_pct= smin=` diagnostics
  added (print-only; probe regression bitwise-identical).
- `work/scripts/d4_s3_tsvd_selftest.py`: **12/12 PASS**
  (`work/logs/stageA/s3_selftest.txt`). Gap: all test matrices deflated at
  k≈n, so the full-m=1000 path was untested — found after the live
  failure; covered later by the offline probe instead.
- `work/scripts/d4_s3_analysis.py`: engagement read-out (works from
  partial/ABORTED logs, no fabricated dJ) + spread gate requiring all 4 τ.

### Offline probe evidence (no AD cost)
- n=2500 cond 2.4: driver TSVD ≡ GMRES at 4.2e-15; independent core copy
  ≡ driver bitwise → full-m=1000 path is correct.
- E4 (n=2500, cond 1e5): GMRES(preconditioned) 5.5e-12 in 2 its vs
  TSVD τ=1e-6 `trueRel=9.9e-07` (unpreconditioned under-solve);
  τ=1e-2 → kept=862, `trueRel=0.79`, `g_keep_frac=0.62`.

### Runs (fresh OUT dirs, SHA1Digest deleted, one reverse job; INIT each: `primalFail=0`, `J=208.00146013851761` bitwise, uniform c_i=1.0)
| τ | outcome | key numbers (REV lines in `s3_rev_tau1em*.log`) |
|---|---|---|
| 1e-2 | **ABORTED** after n=14 (user directive: garbage) | n=15,14: `trueRel=1.000e+00`, `sigma_kept=934/1000` (Amendment-A **ENGAGED**), `dJ_step=−4.36e-17 / −2.13e-16` (roundoff) |
| 1e-4 | **ABORTED** after n=15 (user directive) | `trueRel=1.000e+00`, `sigma_kept=991/1000`, `dJ_step=−1.7136809498217586e-11` vs S1 baseline `+1.4986403061035161e-05` |
| 1e-6 | **CLOSED** at n=15 (user decision) | no truncation (`kept=1000/1000`, `smin=9.899e+01 > τ·σ₁`), `trueRel=2.160e+01`, `dJ_step=+3.2031985154005655e-07` = **2.1% of baseline** |
| 1e-8 | NOT RUN | would duplicate 1e-6 (threshold 0.315 < smin ⇒ identical solve) |

### Root cause (evidence-backed; no code defect)
Live `κ(Ĥ)=3.153345e+07/9.899e+01≈3.2e5`. The pre-registered Arnoldi is
**unpreconditioned** (v₁=rhs/‖rhs‖, no PC) while every successful solve of
this system (S2 GMRES: 7 its, `trueRel=3.638e-11`) used ASM-ILU: at m=1000
the unpreconditioned Krylov recovers only ~2% of the term
(`((√κ−1)/(√κ+1))^1000≈2.7%`, matching the 2.1%), and the non-normal live
spectrum (σ₁=3.15e7, b-mass below σ≈3153) makes τ≤1e-4 truncation annihilate
ψ entirely.

### Verdict (Step 3, recorded 2026-10-22)
**GATE NOT EVALUATED (neither PASS nor FAIL)** — partial grid (2 aborted +
1 partial + 1 not run); no dJ fabricated. Amendment-A engagement WAS
satisfied (934/1000 ≤ 0.95·m′), so this is not the INOPERATIVE case; it is
a user decision point taken explicitly: **record partial → Step 4**
(alternatives declined: ~7 h backfill for a fore-ordained spread FAIL;
post-number preconditioned-TSVD amendment). Protocol record:
`DAContrailFoam_adjoint_decision_protocol.md` §"Step-3 execution record".
τ-stability: **no evidence either way**.

### Artifacts
| path | role |
|---|---|
| `work/scripts/d4_s3_tsvd_reverse.py` | S3 TSVD driver (NEW) |
| `work/scripts/d4_s3_tsvd_selftest.py` | 12/12 local validation (NEW) |
| `work/scripts/d4_s3_analysis.py` | engagement + spread gate (NEW) |
| `work/logs/stageA/s3_selftest.txt` | selftest output |
| `work/logs/stageA/s3_vs_s2.diff` | audit diff vs S2 driver |
| `work/logs/stageA/s3_rev_tau1em2.log` | τ=1e-2 aborted + S3_ABORTED annotation |
| `work/logs/stageA/s3_rev_tau1em4.log` | τ=1e-4 aborted + annotation |
| `work/logs/stageA/s3_rev_tau1em6.log` | τ=1e-6 closed at n=15 + S3_CLOSED annotation + S3DIAG |
| `work/logs/stageA/s3_tau1em{2,4,6}/` | OUT dirs (no result files — runs incomplete by design) |

**Next actions: Step-4 pre-registration FIRST (solver/preconditioner,
λ/τ/L sets incl. a lag-L definition, cell budget/sequencing, FD H=10,15
extension) — written before any Step-4 number exists.**

## Session — Step 4 (2026-10-22, protocol doc "Step-4 pre-registration" written before any Step-4 number)

### Design decisions (user, pre-numbers)
1. **Solver: preconditioned Krylov** — right-PC Arnoldi on `op·M⁻¹`,
   M = ASM-ILU (the S2 GMRES PC, `ksp.getPC().apply`), m=1000, two-pass
   MGS, deflation 1e-12·‖rhs‖, ψ=Dc·M⁻¹·(V·y); filters
   `ls` (t=g/σ), `lam` (t=g·σ/(σ²+λ), λ=λ_rel·σ₁ per step), `tau`
   (keep σ>τ·σ₁ strict); λ_rel,τ ∈ {1e-2,1e-4,1e-6,1e-8}.
2. **lag-L = ψ-propagation cap** — omit `−(dRdWOld)ᵀψ_{n+1}` from b_n iff
   `(15−n) ≥ L`, L ∈ {2,3,7}; L=7 never triggers in the H=7 window.
3. **Budget: ~36h tier** — 4a FD H=10,15; 4b H=7 core 12 cells
   (B0 + λ×4 + τ×4 + L×3, uniform); 4c H=7 cross-fill hann/halfcos × λ*;
   4d H=5 plateau 3 tapers × λ×4 = 12; 4e bitwise repeat of the final
   reported candidate cell (after Step-5 selection).
4. **Validity gate**: B0 (H=7 uniform, no reg) must reproduce
   `1.0758752333293823e-02` rel ≤1e-6 else driver invalid → STOP.

### 4a — FD extension H=10,15 (complete; protocol doc has the full record)
- `d4_s1_setup_window.py probe_stageA 10` → `probe_stageA_h10` (steps
  6..15); `d4_s1_run_fd.sh` sweeps, all `primalFail=0`.
- H=15 window correctly refused by setup (`H outside (0,15)`) — the H=15
  window *is* the base case; sweep ran on `probe_stageA` directly.
- **FD₁₀ = 6.5084264804227132e-04 (25% rule PASS)**,
  **FD₁₅ = 1.5434504348377232e-03 (25% rule PASS)** — all four H anchors
  now on file (monotone in H: 1.317e-4, 2.913e-4, 6.508e-4, 1.543e-3).

### 4b build — `d4_s4_reg_reverse.py` (NEW; audit clean)
- Verbatim copy of `d4_s3_tsvd_reverse.py` + S4 blocks only;
  `diff -u` → `work/logs/stageA/s4_vs_s3.diff` (301 lines, 12 hunks, all
  mapped: header/env-table/cell-table/solve_reg/L-cap/caller/B0-check/
  result-writer).
- Cell table at import: `D4_S4_CELL` ∈ B0 | lam1em{2,4,6,8} |
  tau1em{2,4,6,8} | L2 | L3 | L7 (refuses others; `D4_S3_TAU` NOT used).
- Result file extras: `cell=`, `mode=`, `param=`, `lcap=`,
  `method=krylov_pc_filter`, `m=1000`, `b0_check_rel=`.
- Built-in B0 gate print: `REV: S4_B0_CHECK dJ= ref= rel= PASS|FAIL`.
- **Selftest `d4_s4_reg_selftest.py`: 22/22 PASS**
  (`work/logs/stageA/s4_selftest.txt`) — cell gates; ls≡GMRES (<1e-6,
  rel=4.2e-13) on well-cond; τ/λ engagement + shrink on κ=1e8;
  λ→0 ≡ ls (rel=3.0e-16); zero-RHS sentinel 7-tuple; L-cap truth table.

### In-case pre-flight — DONE; B gate PASSED (probe closed at session end)
- `d4_s4_diag_pc_vs_ksp.py` on `probe_stageA` (real n=15 system, asm-ILU),
  log `work/logs/stageA/s4_diag_pc.log` (has the abort annotation):
  | solve | m'/kept | trueRel | scaledRes | dist to GMRES control |
  |---|---|---|---|---|
  | A GMRES control (its=7) | — | 3.637614e-11 | — | — |
  | **B `solve_reg(ls)`** | 1000/1000 | **1.016651e-12** | 2.546521e-15 | **1.492543e-13** |
  | C `solve_reg(tau,1e-6)` | 1000/1000 (no truncation) | 1.016651e-12 | 2.546521e-15 | 1.492543e-13 |
  | D `solve_reg(lam,1e-2)` | **not run** (killed at session close; informational) | — | — | — |
- **B passes the pre-registered B0 predicate** (trueRel ≤1e-6, dist ≤1e-6):
  the S4 driver's own `solve_reg` reproduces the GMRES control on the real
  system → B0 cell expected to PASS; no code defect found.
- Spectrum note (evidence): at n=15 all projected singular values lie in
  ~[0.78, 1.03]·σ₁ (κ(Ĥ)≈1.3, S4DIAG printed per solve) — the
  preconditioned projected operator is near-perfectly conditioned at this
  step, so τ/λ may barely engage here; **per-step S4DIAG spectra inside
  real cell logs are the authority** (lower-n steps may differ).
- Probe killed deliberately before D to close the session cleanly
  (measurement only: no gates, no result files, no checkpoint).
- **Cost measurement vs the pre-registered budget (decision point next
  session).** Probe timings: `solve_reg` = **741 s** (B) / 881 s (C) per
  step for the pinned m=1000 Arnoldi; assembly ≈ 1000 s/step (S2-scale
  baseline step ≈ 1330 s) ⇒ **S4 step ≈ 2070 s ⇒ 7-step cell ≈ 4 h**
  (pre-reg `§ Cells` budget row: 4b = ~20 h for 12 cells ≈ 1.7 h/cell;
  tier ~36–40 h total). If B0's measured elapsed confirms ≈4 h/cell, 4b
  alone ≈ 48 h and the full 27-cell plan ≈ 100 h ⇒ **STOP and put the
  options to the user** (A accept the cost; B pre-registration amendment —
  residual-based early Krylov stop `‖H·t − βe₁‖/β ≤ rtol` ≈ the S2 GMRES
  rule, m′ recorded per step — needs approval + protocol amendment; C trim
  cells — changes the pre-registered set, needs approval). Never shrink
  m=1000 or the cell set silently.

## Session — Step-4b B0 validity cell (2026-10-23) — B0 gate FAIL (launch-config mismatch), STOP

- Container up; probe record verified intact (`s4_diag_pc.log`:
  `DIAG4 B/C/ABORTED/RECORD` lines present — note the real markers are
  `DIAG4 B:` with colon — no stale reverse job).
- B0 launched exactly per restart §5(2):
  `D4_AD_MODE=ADR D4_S2_TAPER=uniform D4_S4_CELL=B0 D4_G5_STEPS=7` on
  `/tmp/stage3/probe_stageA_h7` → OUT `logs/stageA/s4_B0_h7_uniform`,
  log `logs/stageA/s4_rev_B0.log`.
- **Run completed cleanly** (process exited 0): 7 reverse steps
  (n=7..1), `kept=1000/1000` at every step, S4DIAG projected spectra
  κ(Ĥ)≈1.1–2.2 (`sigma_pct` within 0.4–2.2% of σ₁), per-step
  `trueRel` 3.0e-15…1.4e-07, `SWEEP_DONE elapsed=12825.7s`
  (**3.56 h**), rss ≈5.4 GiB peak (VM 8 GB, 1 GB swap engaged, no
  OOM), `J(ADR primal)=97.067669842412656`.
- **Gate: `REV: S4_B0_CHECK dJ/dalpha=-0.025424359433930642
  ref=0.010758752333293823 rel=3.363e+00 FAIL(driver invalid)`**
  (result file `s4_B0_h7_uniform/g5_adr_reverse.txt`,
  `b0_check_rel=3.363e+00`). Pre-registered failure handler applied:
  **STOP — study record, no cell results consumed.** No other cell
  launched; no 4b/4c/4d/Step-5 work started.
- **Diagnosis (evidence only; no gate, number, or goalpost changed):**
  the cell ran on the *truncated window case* while the B0 reference
  and pre-registration pins require the *base case*:
  - reference `s1_h7/g5_adr_reverse_partial.txt` = `steps=15`,
    `J=208.00146013851761`, `partial=1`; actual run `steps=7`,
    `J=97.067669842412656`, `partial=0`;
  - pre-reg INIT pin "J = 208.00146013851761 **bitwise**" violated;
  - pre-reg lag-L window "n = 15 down to 15−H+1" (base-case indices);
  - pre-reg sanity hint expects first term `n=15 ≈
    +1.4986403061035161e-05`; actual first term `n=7 =
    -3.102854120213588e-04` (all 7 terms negative);
  - frozen parent runs (S3) show `REV: case=/tmp/stage3/probe_stageA`
    and `REV: PARTIAL sweep (D4_G5_STEPS=7, n=15..9)`;
  - source of the wrong case: restart-file §5(2) launch template and
    the S4 driver's own docstring launch example both named
    `probe_stageA_h7`. The in-case pre-flight probe of 2026-10-22 had
    run on the *base* case (`DIAG4: case=/tmp/stage3/probe_stageA`,
    J=208.00146013851761) — consistent with the pre-reg, inconsistent
    with the §5(2) template.
- Cost also measured (was the §5(4) decision trigger): **3.56 h per
  7-step cell** ⇒ 4b ≈ 43 h vs pre-reg ~20 h — recorded, but the
  budget decision stays **pending** until B0 is resolved.
- ~~Proposed relaunch~~ → **relaunch APPROVED and EXECUTED
  (2026-10-23, same session):** same env (`D4_S4_CELL=B0`,
  `D4_S2_TAPER=uniform`, `D4_G5_STEPS=7`) on the base case
  `/tmp/stage3/probe_stageA`; OUT `s4_B0_base_uniform`, log
  `s4_rev_B0_base.log`. Launch verified all three config pins
  immediately: `REV: case=/tmp/stage3/probe_stageA`,
  `J(ADR primal)=208.00146013851761` **bitwise** (pre-reg INIT pin ✓),
  `REV: PARTIAL sweep (D4_G5_STEPS=7, n=15..9)` ✓ (identical to frozen
  S3 runs), `REV: TAPER variant=uniform H=7 … i=n-9: n=9..15 c=1.0` ✓.
  The failed window-case run stays on disk as the record
  (`s4_B0_h7_uniform/`, `s4_rev_B0.log`) — no results consumed.
  Gate re-evaluation pending sweep completion (~3.6 h): expect first
  term `n=15 ≈ +1.4986403061035161e-05`, then
  `S4_B0_CHECK` vs 1.0758752333293823e-02 (rel ≤1e-6, unchanged).
  **Mid-run confirmation (2026-10-23 13:17, step 1/7):** `REV: term
  n=15 dJ_step=+1.4986403061035238e-05` vs S1 baseline
  +1.4986403061035161e-05 → rel ≈ 5e-13, positive sign (attempt 1
  first term was −3.103e-04); `REV: S4 n=15 … kept=1000
  trueRel=1.017e-12 scaledRes=2.547e-15 sigma1=1.271071e+00` — matches
  the 2026-10-22 pre-flight leg B (`trueRel=1.016651e-12
  sigma1=1.271071e+00`); step elapsed 1732.5 s ⇒ sweep end ≈16:11.
  `s4_rev_B0_base.log` has the confirmed terms);
  **Session close 2026-10-23 ~14:10: user stops the container —
  attempt 2 killed mid n=13 (2/7 steps done: n=15, n=14 terms
  +1.4986403061035238e-05 / +3.0306845931552099e-05 positive,
  partial_total +4.529324899258734e-05 at 4909 s elapsed). NO
  checkpoint: `save_ckpt` runs only when `D4_G5_CHUNK>0` (this launch
  was unlimited) ⇒ `OUT s4_B0_base_uniform/` is empty and
  `D4_G5_RESUME` is unusable; the partial log
  `s4_rev_B0_base.log` is preserved as the record (attempt-2
  evidence: config pins + first-term sanity all verified). Tomorrow =
  **fresh B0 relaunch (attempt 3)** with the corrected §5(4) template
  (`CELL=B0`, base case, `STEPS=7`, OUT cleared by template, new log
  name to avoid clobbering `s4_rev_B0_base.log`). Handover:
  `RestartOpenCOde_MiMo_session_24Oct2026.md` (sole restart prompt).

## Session — Step-4b B0 attempt 3 GATE PASS + pre-registration amendments B/C (2026-10-28)

- **Attempt-2 post-mortem (expected outcome):** container restarted;
  `s4_rev_B0_base.log` ended mid `n=13` with no error and no
  `S4_B0_CHECK` (user-stopped 2026-10-23; no checkpoint; OUT empty);
  job dead (`ps` → 0). Launch pins + first two terms preserved as the
  attempt-2 record. Frozen evidence untouched.
- **B0 attempt 3 — EXECUTED 2026-10-28 ~07:51 (handover §4(1)/(4)
  template):** base case `/tmp/stage3/probe_stageA`,
  `D4_AD_MODE=ADR D4_S2_TAPER=uniform D4_S4_CELL=B0 D4_G5_STEPS=7`,
  OUT `s4_B0_base_uniform` (cleared, was empty), log
  **`s4_rev_B0_base2.log`** (attempt-1 `s4_rev_B0.log` + attempt-2
  `s4_rev_B0_base.log` never clobbered), SHA1Digest deleted, no
  `D4_G5_RESUME`. Pins verified at launch: `J(ADR primal)=208.00146013851761`
  **bitwise**, `PARTIAL sweep (D4_G5_STEPS=7, n=15..9)`, TAPER uniform
  n=9..15 c=1.0. All 7 terms matched the S1 baseline (n=15
  +1.4986403061035238e-05 rel≈5e-13 … n=9 +7.3984616439154187e-03);
  `SWEEP_DONE elapsed=12955.2s` = 3.60 h.
- **GATE (quoted in full, D-c discipline):**
  `REV: S4_B0_CHECK dJ/dalpha=0.01075875235447611 ref=0.010758752333293823
  rel=1.969e-09 PASS` — rel ≤ 1e-6 vs 1.0758752333293823e-02 ⇒ **the S4
  driver is valid under the registered configuration.** Result file
  `s4_B0_base_uniform/g5_adr_reverse_partial.txt` (`cell=B0`,
  `b0_check_rel=1.969e-09`, `steps=15 partial=1`, `m=1000 mode=ls`).
- **Budget STOP applied** (measured 3.56/3.60 h/cell ⇒ 4b ≈ 43 h vs
  pre-reg ~20 h, ~36–40 h tier). Options A/B/C presented with a status
  brief (FD truths all H; Step-2 CoV record; pre-reg; driver built +
  selftest 22/22; B0 gate).
- **Amendments B + C APPROVED by the user (2026-10-28), recorded in
  full in the protocol doc §"Pre-registration amendment (2026-10-28)":**
  - **B** residual-based early Krylov stop
    `‖H·t − βe₁‖/β ≤ 1e-12` inside `solve_reg` (S2 GMRES-style;
    `m′` per step; fallback full m=1000) — audited-driver edit
    explicitly approved; selftest rerun → NEW output file; new audit
    diff file; **amended B0 re-run must re-satisfy the gate rel ≤ 1e-6
    before any other cell.**
  - **C** trim: 4b → λ×4 only (drop τ×4, L2, L3, L7); 4c unchanged (2);
    4d → uniform+hann × λ×4 = 8 (drop halfcos@H=5); 4e unchanged (1).
    Step-5 taper × λ × two-consecutive-H requirements preserved
    (≥2 tapers × full λ set at H=5 and H=7). λ* rule, sequencing, D-c
    gates unchanged. Remaining 15 cells ≈ 45 h pre-B.
- Next (this session): implement B → selftest rerun → amended B0
  re-run (gate + m′/speed measurement) → `d4_s4_analysis.py` → trimmed
  4b λ×4 cells one at a time.
- **Amendment B implemented (2026-10-28, same session):**
  `d4_s4_reg_reverse.py` gains `D4_S4_EARLY` (default 1) + the
  loop-level check on the cell's filtered `scaled_res = ‖H t − βe₁‖/β ≤
  RTOL` (m′ recorded; `REV: S4EARLY` line; startup banner). Compile
  clean. Selftest reruns (NEW files): `s4_selftest_earlystop.txt`
  **22/22 PASS**, `s4_selftest_earlystop_off.txt` **22/22 PASS**.
- **`d4_s4_analysis.py` BUILT (NEW, mirrors `d4_s3_analysis.py`):**
  parses result files + `REV: S4/S4EARLY/S4_B0_CHECK` lines; per-cell
  relErr vs FD truth (FD₇/FD₅) under D-c 1e-4/1e-3 (both printed with
  the FD-25% note; never a bare PASS); B0 check quoted with ref and
  threshold; λ* = argmin relErr vs FD₇, ties → smaller λ_rel; NOT RUN /
  EXCLUDED states never fabricated. Validation snapshot:
  `logs/stageA/s4_analysis_prelaunch.txt` (B0 attempt-3 relErr=35.93
  matches Step-1's recorded 3.593492e+01 — expected baseline bias).
- **Amended B0 re-run — GATE PASS (2026-10-28 16:24):** launched
  12:24:44 (OUT `s4_B0_base_es_uniform`, log `s4_rev_B0_base3.log`,
  all pins + banner verified). Early stop engaged on **every** step:
  `m′ = 7,5,6,4,6,4,4` (n=15..9), scaledRes ≤ 5.3e-13 ≤ rtol 1e-12,
  trueRel 1.5e-11…4.7e-10; terms match S1 baseline rel ≲ 1e-12.
  **Gate: `REV: S4_B0_CHECK dJ/dalpha=0.010758752333340225
  ref=0.010758752333293823 rel=4.313e-12 PASS`** (≤1e-6) ⇒ amended
  driver valid. `SWEEP_DONE elapsed=14342.4s` includes the user's ~1 h
  lid-closed docker pause — clean per-cell cost comes from the next
  cell. (σ₁ ≈ 1.005…1.25 confirms the runbook's near-identity
  projected-spectrum note: the Krylov solve itself is ~5-dim; all
  regularization action is in the filter-vs-D-c comparison, which the
  λ cells now measure.)
- Next: **trimmed 4b one at a time** — lam1em2 → lam1em4 → lam1em6 →
  lam1em8 (corrected base-case template, OUT `s4_<CELL>_h7_uniform`,
  log `s4_rev_<CELL>.log`), then `d4_s4_analysis.py` → D-c table → λ*.
- **4b cell 1/4 lam1em2 LAUNCHED 16:30** (base case,
  `D4_S4_CELL=lam1em2 D4_S2_TAPER=uniform D4_G5_STEPS=7`, OUT
  `s4_lam1em2_h7_uniform`, log `s4_rev_lam1em2.log`; SHA1Digest
  deleted; pins + early-stop banner verified). **State at session
  close (2026-10-28 ~17:13): step 1/7 COMPLETE with `m'=1000` and NO
  `S4EARLY`** — λ_rel=1e-2's filtered floor (`scaledRes=1.255e-02`,
  `trueRel=1.369e-02`) is far above rtol ⇒ λ cells run full m=1000
  ≈3.5 h/cell; first term banked: `+1.4798299531324141e-05`
  (positive, ≈1.25e-02 rel off the ls baseline — expected λ=1e-2
  perturbation; sanity reference). Remaining 6 steps running when the
  session closed. No checkpoint
  (`D4_G5_CHUNK=0`): if the container is stopped, OUT stays empty —
  relaunch fresh after preserving the partial log (never overwrite
  evidence). Handover: **`RestartOpenCOde_MiMo_session_30Oct2026.md`
  (sole restart prompt; renamed from 29Oct, the 24Oct file removed).**
- **Session close (2026-10-28 ~17:10):** lam1em2 left RUNNING (launched
  16:30:53, pins verified, first assembly done, first Krylov in
  progress; docker left up per user). Handover:
  **`RestartOpenCOde_MiMo_session_30Oct2026.md`** (sole restart
  prompt, renamed from 29Oct); superseded `RestartOpenCOde_MiMo_session_24Oct2026.md`
  moved to `work/backup/superseded_28Oct2026/`.
- **PENDING DOCUMENTATION (user request 2026-10-30 — NOT YET DONE,
  carry in every handover until completed):** when the Step-4
  regularization assessment is complete (4b λ×4 → `d4_s4_analysis.py`
  D-c table + λ* → 4c/4d/4e → Step-5), write it up in
  `work/src/cassandra/dafoam_env_doc/dafoam_adjoint_derivation_texdir/dafoam_discrete_adjoint.tex`
  — the §"Regularized Krylov solution of the discrete adjoint" (and
  wherever else it fits), **including a plot of the relative residuals
  as a function of λ** (λ_rel ∈ {1e-2,1e-4,1e-6,1e-8}; residual data
  source: `REV: S4` `scaledRes`/`trueRel` floors + result files
  `s4_lam1em*_h7_uniform/g5_adr_reverse_partial.txt` via
  `d4_s4_analysis.py` output — pick the exact per-λ residual quantity
  from the analysis at write-up time, state its definition in the
  caption). Figure goes in the .tex (graphics + caption with the D-c
  semantics; never bare PASS language). **Do not forget: this item is
  duplicated in `RestartOpenCOde_MiMo_session_30Oct2026.md` §4/§6.**

## Session — Step-4b λ cells lam1em4 + lam1em6 COMPLETED (2026-10-30) — 3 of 4 λ cells done, NO job running at close

- **lam1em4 DONE (4b cell 2/4):** attempt1 (launched 2026-10-29
  16:19) died mid-sweep when the container stopped at session close —
  terms n=15..12 banked, killed during the next `dRdWT` assembly;
  frozen as `s4_rev_lam1em4_attempt1.log`. Relaunched fresh (no
  `D4_G5_RESUME`, no ckpt) 2026-10-30 07:06:58 → **`REV: DONE`
  11:12:41, `REV: SWEEP_DONE elapsed=14727.0s` (~4.09 h, clean)**,
  log `s4_rev_lam1em4.log`, OUT `s4_lam1em4_h7_uniform/`. Result
  `g5_adr_reverse_partial.txt`: **`dJ/dalpha=0.0033398656400707612`**,
  identity all correct (`cell=lam1em4 taper=uniform taperH=7
  steps=15 param=1.0e-04 partial=1`), J bitwise
  208.00146013851761. **0 `S4EARLY` — full m′=1000 every step**
  (λ=1e-4 floor `scaledRes≈1.27e-04…1.39e-04` ≫ rtol 1e-12).
  All 7 terms positive (n=15 `+1.4984498357033034e-05` … n=10
  `+9.4855212458250324e-04`, n=9 `+2.1615373887958517e-03`).
- **lam1em6 attempt1 died 2026-10-30 13:02:36** (launched 11:25:05;
  terms n=15..14 banked, killed during `dRdWT` assembly for n=13) —
  frozen as `s4_rev_lam1em6_attempt1.log`.
- **lam1em6 DONE (4b cell 3/4) — governing record:** relaunched
  2026-10-30 14:11:23 → **`REV: DONE` 18:14:09,
  `REV: SWEEP_DONE elapsed=14553.6s` (~4.04 h, clean; monitored live
  this session)**, log `s4_rev_lam1em6.log`, OUT
  `s4_lam1em6_h7_uniform/`. Pins verified at launch
  (`J(ADR primal)=208.00146013851761` bitwise, `PARTIAL sweep
  (D4_G5_STEPS=7, n=15..9)`, early-stop banner). Result
  `g5_adr_reverse_partial.txt`: **`dJ/dalpha=0.010572114028148318`**,
  identity all correct (`cell=lam1em6 taper=uniform taperH=7
  steps=15 param=1.0e-06 partial=1 m=1000`). **0 `S4EARLY` — full
  m′=1000 every step** (λ=1e-6 floors `scaledRes≈1.27e-06…2.79e-05`,
  still ≫ rtol). All 7 terms positive and growing in magnitude as
  λ_rel shrinks: n=15 `+1.4986384011598255e-05` → n=10
  `+3.0753542000545864e-03`, n=9 `+7.266708999254165e-03` (no sign
  flips in this cell — flips were lam1em2-specific at n=10/n=9).
- **λ-cell trend (observed, NOT a gate):** dJ/dalpha moves toward
  the B0/ls reference `0.010758752333340225` as λ_rel ↓ —
  lam1em2 `-2.886e-04` (λ=1e-2), lam1em4 `+3.340e-03` (1e-4),
  lam1em6 `+1.057e-02` (1e-6). The D-c relErr comparison via
  `d4_s4_analysis.py` is the gate; no relErr computed this session
  (analysis runs only after all four λ cells).
- **User decisions carried:** keep all 4 λ cells (29 Oct); "no new
  runs today" honored — **lam1em8 NOT launched** (next session's
  first action).
- **State at session close (2026-10-30 ~18:20): NO reverse job
  running** (`ps` count 0), docker `dafoam-dev` left up, memory
  clean (free ≈4 GB). **Safe to close the laptop** — nothing to
  lose: all four completed cells have result files + frozen logs;
  the remaining cell (lam1em8) has not started (no half-written OUT
  to worry about). Peak rss observed this session ≈5.3–5.6 GB.
- **Next session (2026-10-31) first action:** launch **lam1em8**
  (4b cell 4/4, corrected base-case template, `D4_S4_CELL=lam1em8`,
  OUT `s4_lam1em8_h7_uniform`, log `s4_rev_lam1em8.log`), then
  `d4_s4_analysis.py` → D-c table vs FD₇ + **λ\*** → 4c → 4d →
  Step-5 → 4e. Handover: **`RestartOpenCOde_MiMo_session_31Oct2026.md`
  (sole restart prompt); superseded
  `RestartOpenCOde_MiMo_session_30Oct2026.md` moved to
  `work/backup/superseded_30Oct2026/`.**
- **PENDING DOCUMENTATION item above: unchanged, still NOT DONE —
  carry until completed.**

## Notes

The implementation should stay intentionally narrow and reviewable. The first milestone is not a full DAFoam contrail solver; it is the reduced gas-phase path that matches the validated CASSANDRA no-PBE physics.

## Session — Step 4c complete; first Step-4d H=5 case done (2026-11-03)

**Restart source of truth:** `/Users/lbosc/dafoam-source-docker/RestartOpenCOde_MiMo_session_03Nov2026.md` is the current self-contained restart prompt. It supersedes the 31-Oct prompt's status and resume instructions. Preserve this runbook's pre-existing uncommitted edits; do not commit unless asked.

### Completed since the 31-Oct handover

- **4b H=7 uniform λ sweep: all four cells complete.** The formal output is `work/logs/stageA/s4_analysis_post4b_20261103.txt`.

  | Cell | `dJ/dalpha` | relErr vs FD7 | D-c primary `1e-4` / secondary `1e-3` |
  |---|---:|---:|---|
  | lam1em2 | -2.8861340488430074e-4 | 1.991 | neither met |
  | lam1em4 | 3.3398656400707612e-3 | 10.47 | neither met |
  | lam1em6 | 1.0572114028148318e-2 | 35.29 | neither met |
  | lam1em8 | 1.0756857280308384e-2 | 35.93 | neither met |

  The pre-registered `lambda*` rule selects `lam1em2` (`lambda_rel=1e-2`) as the lowest-relErr candidate, **not as a D-c pass**. All results share `J=208.00146013851761`; λ runs reached full `m'=1000` on all steps, as expected from the filtered residual floors.
- **4c H=7 taper cross-fill: both cells complete.**
  - Hann, `lam1em2`: `dJ/dalpha=-0.0034961935835706296`, relErr vs FD7 = 13.00; log `work/logs/stageA/s4_rev_lam1em2_h7_hann.log`.
  - Half-cosine, `lam1em2`: `dJ/dalpha=0.0013728657247481916`, relErr vs FD7 = 3.713; `SWEEP_DONE elapsed=17662.7s`, log `work/logs/stageA/s4_rev_lam1em2_h7_halfcos.log`.
  - Both miss both D-c thresholds. The refreshed table is `work/logs/stageA/s4_analysis_post4c_20261103.txt`.

### Step-4d H=5 progress and queue failure

- The first H=5 case, `lam1em2` uniform, completed on `/tmp/stage3/probe_stageA` with `D4_G5_STEPS=5`, window `n=15..11`. `SWEEP_DONE elapsed=11160.5s`; `dJ/dalpha=0.00020610595767556498`, `J=208.00146013851761`; relative error vs FD5 is `0.5649136` (neither D-c threshold met). Evidence: `work/logs/stageA/s4_rev_lam1em2_h5_uniform.log` and `work/logs/stageA/s4_lam1em2_h5_uniform/g5_adr_reverse_partial.txt`.
- The detached queue then stopped before launching `lam1em4` uniform: `work/logs/stageA/s4_h5_sequence_20261103.log` records exit 127; `work/logs/stageA/s4_rev_lam1em4_h5_uniform.log` says `./scripts/d4_adr_env.sh: No such file or directory`. Root cause: queue omitted `cd /workspace` before using that relative path. The `lam1em4` result directory exists but is empty; no other H=5 cases ran. No reverse or queue process was active at final status check. This is a wrapper/cwd error, not a solver failure.
- User instruction (2026-11-03): do not run any additional case in this session. For a future session, first inspect the container, queue log, and processes; do not re-launch the faulty queue. Resume remaining seven approved cases serially, explicitly from `/workspace`. Preserve the 66-byte launch-error log by renaming it to a unique `*_launch_error_20261103.log` before using the canonical log filename; the empty output directory may be reused. Confirm the executable env script, base-case/H5 pins, result identity, and completion after every run.
- After all eight H=5 cases are complete and verified, run formal S4 analysis once to a new file (e.g. `s4_analysis_post4d_20261103.txt`) using `D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python scripts/d4_s4_analysis.py` from `/workspace`; then evaluate Step 5 against its unchanged pre-registration.

### Decision and documentation notes

- A Step-5 plateau is already impossible under its necessary H=7 D-c condition: none of the four H=7 uniform λ cells meets either D-c threshold. H=7 uniform signs also differ across λ. Finish the registered H=5 runs and record all criteria; do not reclassify this as a plateau.
- There is a coverage inconsistency to report, not silently repair: the amendment-C rationale says the Step-5 grid retains at least two tapers across the full λ set at H=7, but amended 4c registers only Hann and half-cosine at `lambda*`. Do not add H=7 taper×λ runs or change the pre-registration without user approval.
- Run 4e only if Step 5 selects a reported candidate under the existing protocol. If no plateau/candidate is selected, do not invent one; report that 4e is not triggered and ask the user whether to pursue Step-6 branch A (NILSS/NILSAS) or branch B (frozen-closure mean adjoint).
- Still pending after the assessment: update `work/src/cassandra/dafoam_env_doc/dafoam_adjoint_derivation_texdir/dafoam_discrete_adjoint.tex` with the study and a λ-relative-residual plot using the H=7 uniform logs (`trueRel` and/or `scaledRes`, with the plotted quantity defined in the caption); mirror the final evidence and next decision in this runbook and the current restart prompt.

- **Unchanged execution constraints:** one reverse job at a time; before each reverse launch remove `/tmp/stage3/probe_stageA/dynamicCode/*SHA1Digest*`; always use `D4_AD_MODE=ADR ./scripts/d4_adr_env.sh python ...`; use the base case plus `D4_G5_STEPS=H`, never the `_h5`/`_h7` FD-only case directories; do not overwrite logs/results; no resume/checkpoint is available for this sweep. Do not modify frozen G5/S2/S3/gate/OpenFOAM sources, tolerances, objectives, or physics. No commits unless asked.

## Session — 2026-11-04: handover live-doc convention; 4d case 2/8 running

- **Restart prompt rotation:** `RestartOpenCOde_MiMo_session_04Nov2026.md` is now the sole source of truth (superseded 03Nov note kept with a banner). It is a **living document**: it is to be updated after every state change — reverse launch, step milestones, `REV: DONE`, result verification, analysis, user decision — so the user can close the session/laptop at any time and resume from the file alone.
- **Evidence preserved:** the exit-127 launch log was renamed to `work/logs/stageA/s4_rev_lam1em4_h5_uniform_launch_error_20261103.log`; the old queue log `s4_h5_sequence_20261103.log` is untouched. This session's serial launch records go to `work/logs/stageA/s4_h5_sequence_20261104.log`.
- **Step-4d case 2/8 launched** 2026-11-04T07:58:27Z: `lam1em4` uniform, H=5, base case `/tmp/stage3/probe_stageA`, `D4_S4_CELL=lam1em4 D4_S2_TAPER=uniform D4_G5_STEPS=5`, OUT `s4_lam1em4_h5_uniform`, log `s4_rev_lam1em4_h5_uniform.log`. Identity accepted: `J=208.00146013851761`, `REV: PARTIAL sweep (D4_G5_STEPS=5, n=15..11)`. Steps n=15 and n=14 finished with `m'=1000` and no early stop. One reverse job at a time; remaining cells after it: lam1em6/lam1em8 uniform, then hann × lam1em2/4/6/8.
- Safe-close rule recorded in the handover: these cases have no checkpoint; if a suspended/stop container leaves the active log without `REV: DONE`, preserve the partial log as `*_interrupted_<UTCdate>.log`, rule out a real solver/PETSc/OOM error, and relaunch fresh — never `D4_G5_RESUME`, never overwrite (the driver writes results with mode `"w"`).
