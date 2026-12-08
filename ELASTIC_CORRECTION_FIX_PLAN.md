# Plan: fixing the elastic strain-rate correction

Delivered as **one PR** (branch `adm/fix_corr`).

**Status:** Steps 1–8 done; benchmarked against `main` (see Risks).

References:

- Findings: `docs/derivations/tensor_reduction_audit.md` (S*, D* IDs)
- Math: `docs/derivations/tensor_reduction.typ` (up to `<series-eff>`), `docs/derivations/noncoaxial_reduction.typ` (`<eff>`, `<constitutive>`, `<scalar>`).
  The remaining formulas (recovery, history update, nonlinear closure, tangent) are stated in §1 so this plan stands on its own.

---

## 1. Target formulation

Composite: a `SeriesModel` with leafs *l* (any rheology) and `ParallelModel` blocks *b*. A block holds direct elements (dashpots, springs *s*) and `SeriesModel` sub-branches *j* made of leaf elements only. A block is **history-bearing** if it contains a spring.

### 1.1 Coefficients

Per history-bearing block *b* and sub-branch *j*, with every element represented by its secant viscosity η (spring: η = GΔt):

- η_M,j = (Σ_{elements of j} 1/η)⁻¹
- η*ᵢ = 1 for a direct spring; η*ᵢ = η_M,j/(GᵢΔt) for spring *i* of sub-branch *j* (its **own** G)
- η_KV,b = Σ_{direct elements} η + Σ_j η_M,j

### 1.2 History tensor and scalar equation

- **H** = Σ_{outer-series springs k} τᵒ_k/(2G_kΔt) + Σ_b (1/(2η_KV,b)) Σ_{i∈b} η*ᵢ τᵒᵢ
- **E** = ε̇ + **H** (assembled as a tensor); E_II = second_invariant(**E**); **n** = **E**/E_II
- The global equation is the invariant of the assembled tensor: (series-leaf strain rates at τ_II) + Σ_b (block unknown) = E_II. It is **never** ε̇_II + Σ(...)_II.

### 1.3 Shifted local unknowns

Elastic state functions ignore τ0. So inside a history-bearing block the graph unknowns are **shifted** values: x̃_b (block strain rate) and x̃_j (sub-branch stress) of the history-free problem with the same τ and the same coefficients. The shifted tensors x̃_b **n** and x̃_j **n** are all coaxial with τ, which is why the graph's scalar "children − parent" equations are exact.

The physical tensors are:

- ε̇ᵖ_b = x̃_b **n** − (1/(2η_KV,b)) Σ_{i∈b} η*ᵢ τᵒᵢ
- τ_j = x̃_j **n** − (η_M,j/η_KV,b) Σ_{i∈b} η*ᵢ τᵒᵢ + Σ_{k∈j} η*_jk τᵒ_jk

### 1.4 Nonlinear elements in history-bearing blocks (exact)

A state-dependent element must be evaluated at its **physical** state, but the coefficients in §1.3 depend on those same states. The loop is closed with physical invariants as extra unknowns:

- **e_b** ≈ (ε̇ᵖ_b)_II for a block with a state-dependent direct element
- **t_j** ≈ (τ_j)_II for a sub-branch with a state-dependent element

with closure residuals built from assembled tensors:

- r_b = e_b − ‖x̃_b **n** − Σ η*ᵢ τᵒᵢ/(2η_KV,b)‖_II
- r_j = t_j − ‖x̃_j **n** − (η_M,j/η_KV,b) Σ_{i∈b} η*ᵢ τᵒᵢ + Σ_{k∈j} η*_jk τᵒ_jk‖_II

Secant viscosities come from the existing state functions, evaluated at the physical invariants (so no `compute_viscosity` is needed and nothing is implicit):

- direct element of block *b*: η = compute_stress(r; ε = e_b)/(2 e_b)
- element of sub-branch *j*: η = t_j / (2 compute_strain_rate(r; τ = t_j))

The graph equations use the same secant viscosities on the shifted unknowns. The element's contribution is its state function at the physical argument, rescaled:

- direct element: compute_stress(r; ε = e_b) · x̃_b/e_b
- sub-branch element: compute_strain_rate(r; τ = t_j) · x̃_j/t_j

Because the graph, **H**, and the closures all use one set of coefficients evaluated at (e_b, t_j), the converged solution satisfies the tensor equations exactly. Linear elements give ratios that don't depend on their argument, so they reduce to today's evaluation. **Zero-argument guard:** the ratios x̃/e and x̃/t use the package's `safe_inv` pattern, which stays compatible with the sparsity tracer.

Blocks and sub-branches where every element is state-independent get **no** extra unknowns. Their coefficients are constant within the step.

### 1.5 Recovery and history update (after the solve)

- τ = τ_II **n**
- ε̇ᵖ_b and τ_j from §1.3, using the converged coefficients
- one tensor per spring, in `global_eltype_numbering` order:
  - outer-series spring: τ
  - direct spring of block *b*: τᵒ_s + 2G_sΔt ε̇ᵖ_b
  - spring of sub-branch *j*: τ_j
- check (in tests): τ = Σ_{direct} (stress at ε̇ᵖ_b) + Σ_j τ_j

### 1.6 Tangent

τ = τ_II(x(ε̇)) **n**(x(ε̇), ε̇). Differentiate the residual with respect to the ε̇ tensor components (ForwardDiff over an `SVector`), solve J dx/dε̇ = −∂R/∂ε̇, and chain through **n**. With coefficients that don't depend on the state this reduces to the symmetric form dτ = τ_II' **n**⟨**n**, dε̇⟩ + (τ_II/E_II)(dε̇ − **n**⟨**n**, dε̇⟩). With state-dependent coefficients it is non-symmetric in general.

### 1.7 Assumptions (documented, enforced where possible)

- isotropic laws; inelastic strain rates of outer-series leafs coaxial with τ (J2-type flow)
- sub-branches contain only leaf elements (error otherwise, S3)
- τ0 is supplied in the current frame (the caller rotates it)

---

## 2. Constraints

| Constraint | Test |
|---|---|
| zero allocations in `solve` / residual / Jacobian | `test_allocations.jl` |
| type stability | `test_type_stability.jl` |
| GPU invariants | `test_gpu_invariants.jl` |
| SparseConnectivityTracer compatibility | `test_sparsity_tracer.jl` |
| ForwardDiff Jacobians | `test_jacobians.jl`, `test_jacobian_backend.jl` |
| compile-time structure (`@generated`, literal τ0 indices, extra unknowns decided by type) | design |
| fail-fast on unsupported configurations | `test_simplification_plan.jl` |
| scalar-ε results unchanged, history signed | `test_VE*.jl`, `test_analytical_regressions.jl` |
| unchanged `x` layout for models without state-dependent elements in history-bearing blocks | `test_equation_graphs.jl`, partition tests |

---

## Step 1: References and failing tests (no source changes)

- [x] `test/reference/tensor_reference.jl` (test-only). A monolithic full-tensor solve per step.
  - Unknowns: the τ tensor, the block strain-rate tensors, the sub-branch stress tensors.
  - Residuals: the constitutive laws element by element.
  - Newton with a ForwardDiff Jacobian, which also covers nonlinear laws. No package solver code; only the package's scalar state functions for element laws.
- [x] Topologies:
  - linear: Maxwell `S(η,G)`; KV `S(η₁,P(η₂,G))`; mixed `S(η₁,P(η₂,S(η₃,G)))`; Burgers `S(η₁,G₁,P(η₂,G₂))`; two blocks `S(η₁,P(η₂,G₁),P(η₃,S(η₄,G₂)))`; direct spring plus sub-branch `S(η₁,P(G₁,S(η₃,G₂)))`; two springs in a sub-branch `S(η₁,P(η₂,S(η₃,G_a,G_b)))` with G_a ≠ G_b
  - nonlinear: power law as a direct KV element `S(η₁,P(PL,G))`; power law in a Maxwell sub-branch `S(η₁,P(η₂,S(PL,G)))`; power-law outer leaf with a linear block `S(PL,P(η₂,G))`
- [x] `test/test_elastic_history_tensor.jl`: time loop of `solve` + `elastic_stress_history_2D/3D` against the reference, comparing τ and every spring tensor at every step (`rtol ~1e-9`). Load cases:
  1. constant pure shear
  2. load reversal after n steps
  3. change of direction, pure shear → simple shear
  4. 3D, all six components
  5. scalar ε, constant and reversed
- [x] `@test_broken` for each confirmed failure; record confirmed / not reproduced per ID in the audit notes.

## Step 2: Local fixes and guards

- [x] **S2.** Per-spring η* using each spring's own G. Replace `_η_eff_elastic` (`findfirst`) with a version indexed by position.
- [x] **S3.** `_assert_kv_nesting_supported` rejects **any** composite nested inside a sub-branch of a history-bearing block. Add a `@test_throws "…"`.
- [x] **S13.** The "no spring found" fallback becomes an error.
- [x] **S15, S16, S19.** Remove dead code (`_direct_leaf_correction_scalar`, `strain_rate_correction.jl:97`, `solver.jl:175-178`).
- [x] **S22.** Use `zero` of the element type for fold seeds where the tracer allows it.
- [x] **Trait (exported):** `viscosity_depends_on_state(::AbstractRheology)`, documented for user rheologies.
  - default `true`: selects the exact nonlinear path (§1.4), which is also correct for linear laws, just more expensive;
  - `false` for audited linear rheologies (`LinearViscosity`, `Elasticity`, `IncompressibleElasticity`, `BulkElasticity`, …).
  - The trait only selects between two exact paths, so a wrong `true` costs performance, never correctness. A wrong `false` on a nonlinear law would be silently wrong; say so in the docstring.

## Step 3: Tensor strain rate reaches the residual; single tensor **H** (S1)

- [x] **Confirm the readers of `vars.ε`.** It is expected to be read only by `subtract_parent` for the global equation (`vars[eq.ind_input]`), since `generate_args_template` builds element arguments from `x` and `others`. List any other reader and adapt it.
- [x] `solve`, `tangent`, `tangent_block` and `tangent_tensor` stop reducing ε before the solve. `vars.ε` stays a tensor (or a `Number`) down to the residual.
- [x] **`_history_tensor(c, eqs, x, ε, others)`** (`@generated`): **H** from §1.2, coefficients from §1.1. Constant blocks use constant coefficients; blocks with extra unknowns use coefficients at (e_b, t_j) from `x`. It reuses `_accumulate_weighted_backstress(identity, …)`, `_checked_η_KV` and the literal τ0 offsets (`_branch_tau0_offsets`). For scalar ε it returns a signed scalar.
- [x] **Global residual:** `subtract_parent` for the global deviatoric equation subtracts `second_invariant_value(ε .+ H)`. This replaces both the pre-solve `_direct_leaf_elastic_correction` and `subtract_elastic_correction`.
- [x] **Remove** the scalar implicit path: `subtract_elastic_correction`, `_subtract_first`, `_implicit_elastic_correction`, `_kv_implicit_corrections_scalar`, `_kv_implicit_branch_correction_scalar`, `_nth_true_position`, `_weighted_backstress_scalar`, `_direct_leaf_elastic_correction`. Update the imports in `test/runtests.jl` and `test/test_solver_convergence.jl`.
- [x] **Zero E:** E_II has no derivative at **E** = 0, which a load reversal can pass through. Use a tracer-compatible guard (in the style of `safe_inv`) for the gradient, and add a test that passes through reversal and a test that starts from rest.
- [x] **S24.** For a signed scalar ε, block strain-rate unknowns must not be bounded to be non-negative (`branch_strain_rate_mask`): bound them only for tensor ε, where they are invariants.
- [x] **`effective_strain_rate_correction`** (exported): keep `(c, ε, τ0, others)` for models whose history-bearing blocks have constant coefficients. Add a `(c, x, ε, others)` method for the general case. The old method throws a clear error for models that need `x`.

Exit: Step 1 linear cases match the reference for τ.

## Step 4: Exact nonlinear elements in history-bearing blocks (S4, S5)

- [x] **Equation graph.** For each history-bearing block with a state-dependent direct element, add one unknown e_b; for each sub-branch with a state-dependent element, add one unknown t_j. Decided at the type level (`closure_unknowns`, `closure_offsets`) so other models keep their current graph.
  - New equation kinds `compute_block_strain_rate_invariant` (r_b) and `compute_subbranch_stress_invariant` (r_j), keys `:εII_block` and `:τII_subbranch`. They are the **first local equations of their block** (e_b, then t_j in sub-branch order), with no parent/children contributions (`src/equation_system/closure_unknowns.jl`).
  - `CompositeEquation` gained a `closure` field: the closure index for a block/sub-branch equation, a `BlockClosure` (indices into `x`, τ0 offset) for a closure equation, `nothing` otherwise.
  - Residuals added by `add_closure_residuals` after `subtract_parent`, from the assembled **E**.
  - For scalar ε the closure unknowns are **signed** (package convention); elements are evaluated at |e_b|, |t_j|. An absolute value traps Newton at e → 0 on reversal (power-law secant singular). Scalar mask bounds nothing; tensor mask bounds e_b, t_j.
- [x] **Secant evaluation** (§1.4). `generate_args_template` adds `secant_argument = x[closure]` per equation (after the merge, so it never leaks to siblings); `_evaluate_leaf` rescales state-dependent elements (`_uses_secant`: trait `true`, not elastic, not plastic).
- [x] **One coefficient path**: `_element_viscosity` / `_secant_viscosity` feed `_block_state` (η_KV, W, η_M,j, S_j), used by `_kv_branch_correction` (H) and by the closures. `_η_KV`, `_η_eff_maxwell`, `_weighted_backstress` take the same optional `phys`. Recovery (`_branch_elastic_stress`) still evaluates at ε = 0: Step 5.
- [x] **Layout-dependent API**: `x_keys`, `initial_guess_x` (e_b from the prescribed strain rate, t_j like its sub-branch), `normalisation_x` (residual units: e_b → char_ε, t_j → char_τ), `branch_strain_rate_mask`, `inspect` (closure rows list the elements they serve).
- [x] Allocation, type-stability/JET, sparsity-tracer (local, residual) and GPU tests for PL in a KV block (tensor ε) and in a Maxwell sub-branch (scalar ε).
- [x] **Plastic elements in history-bearing blocks.** Investigated `P(DruckerPrager, η_reg, G)` against a closed-form reference (package convention: λ = 2‖ε̇_b‖, ‖τ_pl‖ = Y + 2η_vp‖ε̇_b‖). Step 1 (no history) matches exactly; afterwards the package ignores the block history (`compute_viscosity(::DruckerPrager) = Inf` makes η_KV = ∞, and the yield condition sees the shifted stress): 85 % τ_II error under constant pure shear, larger on reversal. **Now throws** for plastic elements anywhere in a history-bearing block.
  - Exact formulation (not implemented): at graph convergence 1/(2η_KV) = x̃_b/τ_II, so ε̇_b = (x̃_b/τ_II)(τ − W_b). With M_b = ‖τ − W_b‖, the block term of **H** is W_b x̃_b/τ_II, physical e_b = x̃_b M_b/τ_II, and plastic block contributions rescale by ρ_b = τ_II/M_b (λ equation reads 2x̃_b/ρ_b). All regular in the rigid limit (x̃_b = 0), unlike the secant η_pl = ‖τ_pl‖/(2e_b). A plastic element in a sub-branch reads t_j for its yield condition and rescales λ/2 by x̃_j/t_j. Needs: reference support for plastic, guard for τ_II → 0. Decision pending.

Exit: Step 1 nonlinear cases match the reference **for τ (solve)** in all 12 nonlinear cases. Spring recovery for nonlinear blocks remains `@test_broken` (S5 in `_branch_elastic_stress`, Step 5).

Notes found during Step 4:

- [x] `initial_guess_x` evaluated a power law at a negative scalar ε (`DomainError`), independent of closures. Fixed: element laws at |τ|, |ε|, deviatoric estimates signed by scalar ε (`test_initial_guess.jl`).
- `component_partition` / `dissipation_partition` run on closure models but read shifted unknowns (S23, Step 5).
- Models without state-dependent elements in history blocks keep their layout; their residual gains only a no-op closure pass (measured: see Risks).

## Step 5: Recovery, history update, tangents (S6, S7, S23)

- [x] **`elastic_stress_history(c, x, ε, τ0, others)`** (dimension-agnostic, NTuple-based, allocation-free), following §1.5, with τ_j = 2η_M,j ε̇_b + S_j (equal to §1.3 at convergence, needs no sub-branch index). `elastic_stress_history_2D/3D(c, x, ε, τ0, others)` delegate to it. Exported from `RheologyModels`, in `api.md`.
  - The coaxial overload `(c, τII, ε, τ0, others)` throws for models with springs in blocks.
- [x] **`compute_stress_elastic`:**
  - new `compute_stress_elastic(c, x, ε, others)`: invariants of the §1.5 tensors (signed for scalar ε);
  - `(c, x, others)` is unchanged for models without springs in blocks; with springs in blocks it is exact for a **scalar** `τ0` (direction 1) and throws for a tensor `τ0`, pointing to the ε method (Q2);
  - removed `_branch_elastic_stress`, `_branch_elastic_info`, `_kv_corrections_elastic_stress`.
- [x] **S23:** `component_partition` (hence `dissipation_partition`) evaluates block elements on `physical_solution(c, x, vars.ε, others)`: block entries → ‖ε̇_b‖, sub-branch entries → ‖τ_j‖. Sub-branch equation indices come from `branch_equation_indices`, shared with equation generation. Reference comparison for KV, PL_direct, PL_subbranch. `inspect` reads no unknowns. Elastic partition entries remain history-free state-function values (documented).
- [x] **Tangents** (§1.6): `tangent_tensor` already chained through **n** (Step 3) and differentiates the full residual, closures included. Tested `tangent_tensor` and `tangent` against central differences of `solve` for non-coaxial KV, PL_direct and PL_subbranch (rtol 1e-5).
- [x] Examples run (GLMakie hidden): `Burgers.jl`, `transient_creep.jl`, `SLM.jl` stagnated at round-off before this change (unnormalized solves); they now pass `xnorm0`. Both `elastic_corrections_playground*.jl` passed malformed `τ0`/`P0` (scalar or too short) and v1 an invalid Makie attribute; fixed. `Maxwell_KV_Maxwell.jl`, `GoldsbyKohlstedt_2001.jl`, `Drucker_Prager_dilatancy.jl`, `Maxwell_VEVP*.jl` run. `Maxwell_NonNewtonian_2D.jl` (`lines` undefined) and `Maxwell_Golchin.jl` (non-convergence) fail identically at HEAD; not touched. Running examples overwrites `docs/assets/*.png`; those were reverted.

Exit: met. All Step 1 cases pass for τ and every spring tensor at every step (no `@test_broken` left in the suite); analytical regressions unchanged; tangents match finite differences.

## Step 6: Comments and docs

- [x] Source comments and docstrings: S8, S9, S14, S18 (H and the closure; `solve` docstring lists the closure keys), S10, S11/S12 (sum / inverse sum), S17, S20/S21 (removed with `_branch_elastic_*`); no "Option 3" / "old approach" text left; American spelling in `strain_rate_correction.jl`.
- [x] `docs/src/strain_rate_correction.md` rewritten: assembled tensor **E** (D1/D2), recovery with `elastic_stress_history` (D3), per-spring η* (D4), D5, D6, D8, D10; supported topologies; shifted unknowns; e_b/t_j and their `x_keys`; the trait; implementation table; a reversal + change-of-direction loop for Burgers and a power-law KV block (the comparison against the reference lives in the test suite). All code blocks run.
- [x] `docs/src/api.md`: `elastic_stress_history`; `compute_stress_elastic` shows both docstrings. Docs build (`makedocs`) passes.
- [x] Typst: `noncoaxial_reduction.typ` gains §3–5 (shifted unknowns, recovery, closure). The commented-out draft sections are untouched.
- [x] `CHANGELOG.md` created (Unreleased).
- [x] Audit notes: §4 updated, §5 status per ID.

## Step 7: Follow-up fixes and formal verification

- [x] **Bulk elements in aggregates.** `BulkElasticity` and `BulkViscosity`
  have no deviatoric strain rate: `compute_viscosity_series` returns `Inf`
  (rigid in series). `_element_viscosity` uses `compute_viscosity` for direct
  block elements and `compute_viscosity_series` for sub-branch elements; the
  outer spring correction and the η* weights use `compute_viscosity_series`.
  With `τ0` supplied, a bulk element in the outer series or in a sub-branch
  gave `NaN` or threw on a zero Kelvin-Voigt viscosity. Regression:
  "bulk elements leave the deviatoric response unchanged" in
  `test_formal_correspondence.jl`.
- [x] **Empty history.** A composite without springs accepts `τ0 = ()`;
  `_extract_local_kwargs` passes the empty tuple through to elements that do
  not use it.
- [x] **Nested AD at E = 0.** The second invariant has a finite zero Hessian
  at a zero tensor under nested `ForwardDiff`
  (`test_zero_strain_rate_derivative.jl`).
- [x] **Lean specification of §1.2–1.4.** `formal/Rheology/History.lean` and
  `Closure.lean` prove the reduction `τ = τ_II E/E_II`, the explicit **H**
  formula, the shifted unknowns, the closure residuals for one
  state-dependent element per member, and that a yield condition on the
  shifted stress is wrong in a history-bearing block (`member_shift_eq_iff`).
  Exact fixtures (`formal/fixtures/tensor_networks.tsv`) check **H**, τ_II,
  the stress direction and every spring tensor for the linear topologies.
  Details: `LEAN_FORMALIZATION_PLAN.md`, Step 5. Existence of a root for
  nonlinear closures is not proved.

## Step 8: Plastic elements in sub-branches of history-bearing blocks

- [x] Reference solver: a series `DruckerPrager` (ψ = 0, η_vp > 0) is the
  Duvaut-Lions law ε_pl = max(F(‖τ‖), 0)/(2η_vp) τ/‖τ‖, in the outer series
  or a sub-branch.
- [x] A sub-branch with a non-dilatant `DruckerPrager` gets a `t_j` closure
  (`_uses_secant` holds for plastic laws with `_supports_history_subbranch`).
  The λ equation of the sub-branch receives the sub-branch closure and is
  evaluated at τ = |t_j| (`_local_closure`, `_evaluate_leaf` for
  `compute_lambda`). Its strain-rate contribution is the generic secant
  rescale (λ/2) x̃_j/t_j.
- [x] Block coefficients: η_M,j is assembled from fluidities. The plastic
  fluidity is 2 ε_pl(t_j)/t_j = F(t_j, P)/(η_vp t_j), zero below yield, so a
  rigid element needs no infinite viscosity (`_element_fluidity`,
  `_duvaut_lions_strain_rate`).
- [x] Guard: a direct plastic element, a dilatant or cap plastic element in a
  sub-branch, η_vp = 0, or a pressure-dependent element without `P` in
  `others` throws.
- [x] Tests: `DP_subbranch`, `DP_maxwell_arm` and `DP_outer` against the
  reference for all six load cases (τ and every spring, rtol 1e-9; measured
  ≲ 4e-13). The elements yield after an elastic phase. Partition entries are
  physical (t_j, λ/2). Solve, residual and history update are allocation-free
  and inferred. Guard messages are tested in `test_simplification_plan.jl`.
- Direct plastic elements remain unsupported. With W_b ≠ 0 and τ_II = 0 the
  shifted block equation carries no information about the block coefficient
  `a_b = e_b/M_b`. Supporting them needs a block equation in physical
  invariants, with closures e_b and M_b = ‖τ − W_b‖ and the plastic unknowns
  held as physical values.
- Found while testing: a series `DruckerPrager` forwarded `kwargs` to
  `compute_plastic_strain_rate`, so a block strain-rate unknown `ε` elsewhere
  in the model entered its rate as (λ − ε_b)/2. Fixed, with analytic
  regressions in `test_analytical_regressions.jl`.

---

## Decisions

| ID | Decision |
|---|---|
| Q1 | Nonlinear elements in history-bearing blocks are **supported exactly** (Step 4) |
| Q2 | New `compute_stress_elastic(c, x, ε, others)`; `(c, x, others)` stays, exact except for springs in blocks with a tensor history, where it throws and names the `ε` form (confirmed) |
| Q3 | `viscosity_depends_on_state` exported, default `true` |
| Q4 | One PR |
| Q5 | Plastic elements in sub-branches of history-bearing blocks: supported for a non-dilatant `DruckerPrager` with η_vp > 0 (Step 8) |
| Q6 | Direct plastic elements in history-bearing blocks stay **rejected**: the error names the element and points to the sub-branch and outer-series layouts (`_throw_direct_plastic`); see Step 8 for what support would need |

## Risks

- **x-layout change** for nonlinear history-bearing blocks (new unknowns). This is breaking for users who index `x` by position in those models; the other models keep their layout.
- **Newton robustness** with the extra closure unknowns and near E = 0 (reversal). The reversal and from-rest tests converge; iteration counts are not tracked.
- **Cost:** tensor ε in every residual evaluation, plus the extra unknowns where needed. Measured against `main` 97698df with the local, git-ignored `benchmark/` harness (scalar ε, incompressible springs, BenchmarkTools medians): no new allocations, same iterations; Burgers residual +4 ns with solve not slower; Drucker-Prager residual +8 ns and solve +10% from the relative yield band; a power-law Kelvin-Voigt block, rejected by `main`, solves in about 3 µs.
- **Wrong `false` trait** on a user nonlinear law gives silently wrong results; the docstring must be explicit.
