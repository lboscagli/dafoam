# DAContrailFoamMean — frozen-closure stationary mean design note

**Provenance.** Reconstructed 2026-10-21 by OpenCODE from the summary in
`RestartOpenCOde_MiMo_session_21Oct2026.md` §4a ("delivered IN CHAT ONLY
2026-10-20, not persisted"). The original chat text is not recoverable, so
this file is a *reconstruction*: equations and structure follow the summary
plus `contrailfoam_dafoam_math.tex` notation; **every numeric gate below is
re-proposed and must be confirmed by the user before it is treated as
pre-registered.** Status word: proposed. No code written. No ADR-support
claim; G5/G6 remain pending.

---

## 1. Why this branch exists

The conventional reverse unsteady adjoint on `probe_stageA` exhibits **dual
amplification**: a clean reverse window of only ~6–7 steps, after which the
per-step terms grow ×10² and flip sign (T5 verdict 2026-10-20: NOT PASS,
stopped at n=8; `DAContrailFoam_runbook.md` → "T5"). Fix #1 (derived
old-time reconstruction) and Fix #2 (`readStateVars` pre-materialization)
restored the old-time T pathway and removed the n=11 flip but **did not cure
the amplification**, so the defect is a genuine amplifying direction of the
linearised operator, not an I/O bug.

This branch therefore changes the *problem*, not the solver: replace the
time-marched unsteady state by a **stationary mean-field system with all
closure terms frozen from a base run**. A steady adjoint has no time-marched
dual recursion to amplify, the objective is a plain field functional, and the
control keeps its well-posed gradient path. The price is model bias (§7).

## 2. Governing equations (stationary, compressible, Favre form)

Notation: overbar = Favre mean, `ṽ_i = ρ̄⁻¹·mean(ρ u_i)`; double prime =
Favre fluctuation; `h̃` sensible enthalpy; `Ỹ_k` species mass fraction of the
active species `k ∈ {O2, CO2, H2O}` (N2 inert, reconstructed as
`1 − Σ Y_k`); all fields are time-independent. All unclosed terms are kept
explicit — they are the *frozen fields* of §3.

**Continuity**

    ∇ · (ρ̄ ṽ) = 0

**Momentum**

    ∇ · (ρ̄ ṽ ⊗ ṽ) + ∇ p̄  =  − ∇ · R̄  + ∇ · τ̄  + ρ̄ g

    R̄_ij = mean(ρ u_i'' u_j'')                 (Favre Reynolds / SGS stress, UNCLOSED)
    τ̄_ij = μ ( ∂ṽ_i/∂x_j + ∂ṽ_j/∂x_i − ⅔ δ_ij ∇·ṽ )   (resolved molecular stress)

**Sensible-enthalpy transport**

    ∇ · (ρ̄ ṽ h̃) + ∇ · q̄  =  ṽ · ∇ p̄  +  Φ  +  S_h

    q̄_j  =  −( λ_eff ∂T̃/∂x_j )  +  mean(ρ u_j'' h'')   (molecular + turbulent
                                                         heat flux, UNCLOSED)
    Φ     =  viscous + SGS dissipation (scalar dissipation rate)
    S_h   =  0        (reduced gas phase: no latent heat, no chem heat release)

**Active-species transport** (per k; reduced model, cf. math tex eq. `species`)

    ∇ · (ρ̄ ṽ Ỹ_k) + ∇ · F_k  =  S_k

    F_k,j  =  −ρ̄ D_k ∂Ỹ_k/∂x_j  +  mean(ρ u_j'' Y_k'')   (molecular + turbulent
                                                          species flux, UNCLOSED)
    S_k    =  0        (S_k^chem = 0, S_H2O^aerosol = 0)

**SGS kinetic-energy closure** (the `DADynamicKEqn` equation, made stationary)

    ∇ · (ρ̄ ṽ k) = P_k − ε_sgs + ∇ · ( (μ + μ_t/σ_k) ∇ k )

Filtration vs averaging: if the base state is a Favre-*filtered* LES field
(the code path is dynamic-KEqn LES), replace every mean by a Favre filter and
`R̄_ij` by the SGS stress `τ^sgs_ij`; the algebra and the frozen list are
unchanged. The note is written once for both readings.

## 3. Frozen-field list

Extracted once from a base run (α = 1) and held **constant** for all
optimisation iterations; registered as AD-passive constants, so
`∂(closure)/∂α ≡ 0` by construction — that is the "frozen-closure"
assumption, made explicit rather than implicit.

| symbol | field(s) | source in the existing code |
|---|---|---|
| `R̄_ij` / `τ^sgs_ij` | 6 independent components | resolved stress / `nut` + dynamic coefficient |
| `q̄_j` | 3 components | `alphat`, `kappaEff` path |
| `F_kj` | 3 components × {O2, CO2, H2O} | `DkEff` / `muEff/Sc` path |
| `k`, `ε_sgs`, `ε_tot` | scalars | `turbulenceScales_dynamicKEqn` FO output (`k_res`, `k_tot`, `epsilon_sgs`, `epsilon_tot`) |
| dynamic coefficient, `cellLength`, `τ_eddy`, `η_Kolmogorov` | scalars | same FO output list |
| effective transport | `nut`, `alphat`, `DkEff` | turbulence model |
| enabled `fvOptions`/sources | as configured | case configuration |

## 4. Control and objective

- **Control:** `alphaJet`, `type=patchVar`, `varType=scalar`,
  `patches=["inlet"]`, `components=["solver"]` — identical `inputInfo` to G5.
- **Objective:** `meanTOutlet` on the steady field — same dictionary shape as
  the G5 case spec (`variableVolSum` / `boxToCell` / `varName=T` /
  `multiplyVol=1` / `scale=1/Vtot`), **without** `timeOp` (the state *is* the
  mean) — plus a Tikhonov term on the control:

      J(α) = meanTOutlet(α) + (λ/2) ‖ α − α_ref ‖² ,   α_ref = 1

  λ is a study parameter (ladder D), never silently fixed.

## 5. New solver family `DAContrailFoamMean`

- New `solverName = "DAContrailFoamMean"`, new `DAStateInfo` + `DAResidual`
  subclass; stationary residuals (all `fvm::ddt`/`fvc::ddt` terms removed),
  steady pressure-based iteration (SIMPLE-family) over the same
  thermophysical/ species machinery.
- Frozen fields injected once at initialisation as passive constants.
- **Not used:** timeOp accumulation, the reverse unsteady driver, old-time
  reconstruction (Fix #1/Fix #2), checkpoints, level-2/BDF2 anything — there
  is no time index. This removes the entire defect surface the last four
  sessions had to repair.

## 6. Reuse / no-reuse lists

**Reuse unchanged:** mesh + `constant/` thermophysical and species setup;
`DAFunction` machinery and the `meanTOutlet` dictionary; `inputInfo`
`alphaJet`; PYDAFOAM bindings pattern; route-B Krylov adjoint solve
(explicit `(dR/dW)^T` + GMRES, `d4_g5_adr_reverse.py` *pattern* — as a new
script); gate/analysis harness conventions; probe case infrastructure;
`d4_adr_env.sh` union env.

**No reuse:** `d4_g5_adr_reverse.py` itself (unsteady, must stay unmodified);
`timeOp`/`getdFScaling` weighting logic; `readStateVars` old-time levels and
both reconstruction fixes; T5 checkpoint artifacts; the 960-step G5 FD matrix
as a gate (different objective functional — no time average).

## 7. Validation ladder A–E and milestones M0–M3

Numeric gates are **re-proposed pending user confirmation** (see provenance).

| rung | question | gate (re-proposed) |
|---|---|---|
| A | does the stationary primal converge? | normalised max residual ≤ 1e-6 and flat (<1% change) over ≥50 iterations; zero active `ddt` terms asserted |
| B | is the frozen injection faithful? | frozen fields bitwise-equal to source run; global mass/energy balance ≤ 1e-9 relative |
| C | is the gradient right? | FD h-sweep 25% rule **and** `|AD−FD|/|FD| ≤ 1e-4` (same acceptance as protocol Step 5) |
| D | is λ well-posed? | across λ decades (1e-6…1e0): α* and J spread ≤ 5% within the flat region |
| E | does the surrogate predict the unsteady truth? | stationary `meanTOutlet` vs base-run time mean within 5%; **and** sign/magnitude of `dJ/dα` consistent with the unsteady FD anchor (protocol Step 1 numbers) |

| milestone | deliverable | rungs |
|---|---|---|
| M0 | **stats extractor** — standalone script, *no DAFoam code*: walks a base run's time dirs, writes the frozen-field files of §3 | B (part) |
| M1 | `DAContrailFoamMean` stationary primal with frozen injection | A, B |
| M2 | stationary AD path (reverse or forward) + gradient verification | C |
| M3 | Tikhonov-regularised loop; deliver α* with error bars vs the unsteady anchor | D, E |

M0 is the same item as "Prompt D (fallback / branch)" in the restart file
§5 and can run in parallel with protocol Steps 2–6 without touching ADR code.

## 8. Limitations (binding for any claim made from this branch)

1. **Frozen closure bias:** `∂(closure)/∂α = 0` drops the turbulence/response
   term; gradients are systematically biased exactly as in frozen-turbulence
   RANS optimisation. Direction and size of the bias are unknown a priori.
2. **Mean-of-nonlinearity error:** the steady solution of the *mean* equations
   is not the mean of the unsteady solution (residual stress/flux divergence
   does not vanish). Ladder E quantifies, but does not remove, this.
3. **Stationarity assumption:** a jet/contrail may have no attracting steady
   solution (shedding, buoyancy plumes); non-convergence is a *result*, not a
   bug, and must not be papered over with looser tolerances.
4. **Scope:** mean objective only; instantaneous/unsteady objectives are out
   of scope. No PBE/aerosol coupling (reduced gas phase).
5. Status words: *proposed*. Never "ADR support", never "G5 passed".
