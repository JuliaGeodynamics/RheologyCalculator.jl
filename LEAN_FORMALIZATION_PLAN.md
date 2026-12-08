# Plan: formalizing RheologyCalculator.jl in Lean

Lean 4 + mathlib as a specification and proof layer alongside Julia, in `formal/`
(see `formal/README.md` for commands and the coverage table). The proofs are
about the mathematics; the Julia package is linked to them by tests against
exact rational fixtures exported from the same Lean definitions. Until an
implementation bridge is proved (step 7), the package is *tested against* a
formal specification, not formally verified end to end.

## Verification contract

| Claim | Required evidence |
|---|---|
| Mathematical correctness | Lean theorem over ℝ (or a field) |
| Correct equation generation | proof that generated residuals represent the network |
| Julia implementation agreement | implementation correspondence proof, or explicitly bounded tests |
| Floating-point accuracy | error bounds or certified numerical checks |

Every theorem states its assumptions (positive viscosity, positive time step,
valid history lengths, differentiability, nonsingular Jacobians). Zero
viscosity and zero strain rate are handled separately. CI builds the proofs
with warnings as errors (so `sorry` fails), audits theorem axioms
(`Audit.lean`), regenerates the fixtures (`Export.lean`) and fails if they
change.

## Layout

```text
formal/
  Rheology/
    Tensor.lean     Voigt conventions, second invariant
    Materials.lean  material laws
    Maxwell.lean    backward-Euler Maxwell element
    Network.lean    series/parallel networks of affine elements
    Equations.lean  generated equation graph and residuals
    History.lean    elastic-history reduction (linear)
    Closure.lean    shifted and closure unknowns of history-bearing blocks
    Encoding.lean   n-ary composites as binary networks
    Tangent.lean    implicit-function tangents, affine Newton step
    PowerLaw.lean   power-law viscosity
    DruckerPrager.lean  regularized Drucker–Prager plasticity
    DruckerPragerCap.lean  continuity of the Drucker–Prager cap
    YieldSurfaces.lean  hyperbolic, modified Cam-Clay, rate-and-state
  Audit.lean        axiom audit (must `import all` every module)
  Export.lean       exact rational fixtures → fixtures/*.tsv (`lake exe export`)
test/test_formal_correspondence.jl
```

## Step 1: Lean project and CI

- [x] `formal/` with pinned Lean (v4.36.0) and mathlib; `warningAsError`.
- [x] CI job `formal`: build, axiom audit, fixture regeneration check, mathlib cache.
- [x] `Audit.lean` imports every module with `import all` (a plain import hides
  theorem bodies and the audit then checks nothing); errors on unaudited modules
  and on fewer than the known number of theorems.
- [x] Coverage table in `formal/README.md`.

## Step 2: Tensor conventions and linear materials (first milestone)

Targets: `tensor_helpers.jl`, `strain_rate_correction.jl`, `LinearViscosity`,
elastic laws.

- [x] Voigt contraction doubles the off-diagonal products; squared invariant in
  2D (`zz = -xx - yy`) and 3D; nonnegativity; scaling law; signed scalar.
- [x] Viscous inverse, nonnegative dissipation, tangent.
- [x] Maxwell backward-Euler update satisfies its constitutive equation, is
  unique, has the shifted form, consistent tangent, positive tangent.
- [x] Julia correspondence: invariants, viscous law, scalar Maxwell (`solve`,
  `tangent`, `elastic_stress_history`) including reversal, non-coaxial 2D/3D
  tensor Maxwell update and `tangent_tensor`.
- [x] Bug: nested AD of the invariant at a zero tensor gave a `NaN` Hessian;
  `_invariant_sqrt` now uses `safe_sqrt`; regression in
  `test_zero_strain_rate_derivative.jl`.

## Step 3: Network composition (scalar)

- [x] `Network.lean`: binary tree of affine elements (strain rate
  `a τ + b`, `a > 0`; dashpot `a = 1/(2η)`, `b = 0`; backward-Euler spring
  `a = 1/(2GΔt)`, `b = -τ₀/(2GΔt)`), relational semantics (series: same stress,
  strain rates add; parallel: same strain rate, stresses add).
- [x] Theorem: every well-formed network is equivalent to one affine law with
  recursively computed compliance `A > 0` and offset `B`; hence the stress for a
  prescribed strain rate exists and is unique.
- [x] n-ary series/parallel composites equal the right-nested binary ones:
  covered by the correspondence tests, not proved.
- [x] Julia correspondence: the linear topologies of
  `test_elastic_history_tensor.jl` (Maxwell, KV, mixed, Burgers, two blocks,
  direct spring plus sub-branch, two springs in a sub-branch) and spring-free
  deep nesting, with nonzero history, scalar ε including reversal.

- [x] Bug: `extract_local_kwargs` read `τ0[1]` for elements that do not use
  `τ0`, so a spring-free composite with `τ0 = ()` threw a `BoundsError`.
- [x] `leafStates_valid`: the recovered element stresses satisfy their element laws.

Acceptance: correctness for arbitrary linear scalar network trees, not only
named examples. Met for the network stress (`holds_stress_iff`).

## Step 4: Equation generation

- [x] `Equations.lean`: `Composite` (own elements plus sub-composites, series
  and parallel alternating with depth) and `equations`, mirroring
  `generate_equations` (depth-first preorder; one unknown per composite; `x 0`
  is the prescribed strain rate); `residual` mirrors `compute_residual`
  (element sum at the own unknown + children unknowns − parent unknown).
- [x] Indices: `selfs_root` (the equation indices are `1, …, size` in
  generation order, so distinct and equal to positions); `parent_lt_self`.
  Sibling branches get disjoint consecutive ranges (by `selfs_equationsList`).
- [x] Soundness (`sound`, `sound_root`): if every residual vanishes, each
  composite obeys its effective affine law, so the root stress is
  `(ε - B) / A`, unique. Assumes positive compliances and nonempty composites.
- [x] Julia correspondence (`fixtures/equations.tsv`): equation indices,
  parents, children, residual values at a trial point, and the solved stress
  for Burgers, two blocks, deep nesting, and nested sibling branches.
- [x] Completeness (`exists_root`): for every prescribed strain rate the
  generated system has a root, built from the effective laws (`vals`:
  `(v - B)/A` for a series composite, `A v + B` for a parallel one, per
  disjoint index range). With `sound_root`, the root stress exists and is
  unique.
- [x] Volumetric equations: soundness and completeness hold for any composite
  whose effective compliances are nonzero (`NonDeg`), which covers positive
  (deviatoric) and negative (volumetric, `θ = -(P - P₀)/(KΔt)`) compliances
  (`positive_nonDeg`, `negative_nonDeg`). The deviatoric and volumetric passes
  share one solver vector on disjoint index ranges, each with its own input at
  parent index 0 (`exists_root_two`, `sound_two`). Julia correspondence
  (`fixtures/volumetric.tsv`): indices, residuals, root and pressure of a
  composite with bulk, compressible and incompressible elements, with pressure
  histories.
- [x] Bug: `BulkElasticity` and `BulkViscosity` fell back to
  `compute_viscosity = 0` in series deviatoric aggregates, where an element
  without deviatoric strain rate is rigid. With `τ0` supplied, a
  `BulkElasticity` in the outer series or a bulk element in a block sub-branch
  gave `NaN`, or threw on a zero Kelvin-Voigt viscosity. They now have
  `compute_viscosity_series = Inf`; the series aggregates use
  `compute_viscosity_series`, direct block elements `compute_viscosity`.
  Regression: Lean's `mixed` network with bulk elements at every position.
- [x] `Composite.law` equals `Net.compliance`/`Net.offset` of the binary
  encoding (`toNet_law`, `toNet_stress`, `Encoding.lean`), so n-ary composites
  and right-nested binary networks are proved equivalent.

Notes:

- `lean --run` cannot interpret the mutual definitions; fixtures are generated
  by the compiled `lake exe export`.

## Step 5: Elastic-history reduction and closure unknowns

Source: `ELASTIC_CORRECTION_FIX_PLAN.md` §1, `docs/derivations/*.typ`.

- [x] `Net` generalized to offsets in a real vector space (scalars or Voigt
  tensors); `holds_iff`, `holds_stress_iff`, `leafStates_valid` hold there.
- [x] `History.lean`: `history = -offset` (Julia's `H`); elastic history only
  shifts the strain rate (`holds_iff_historyFree`); the stress is coaxial with
  `E = ε + H` (`stress_coaxial`); for any degree-one homogeneous invariant,
  `τ_II = E_II / A` is the history-free scalar stress at `E_II`
  (`stress_historyFree_scalar`) and `τ = τ_II E / E_II` (`reduction`). Holds
  for reversed and non-coaxial histories, multiple springs and nested
  sub-branches; `E = 0` gives `τ = 0`.
- [x] Julia correspondence (`fixtures/tensor_networks.tsv`): `H` from
  `effective_strain_rate_correction`, `τ_II` from `solve`, the direction
  `τ = τ_II E / E_II`, and every spring tensor from `elastic_stress_history`,
  for all linear topologies under pure shear, simple shear, reversal and zero
  strain rate with non-coaxial histories.
- [x] `history` equals the explicit formula
  `Σ_k τ0_k/(2G_kΔt) + Σ_b Σ_i η*_i τ0_i/(2η_KV,b)`: histories add in series
  (`history_seriesOf`), a block's history is its viscosity-weighted member
  history over `η_KV = Σ η_j` (`history_parallelOf`, `viscosity_parallelOf`),
  and a spring of a member with viscosity `η_M` contributes `η* τ0/2` with
  `η* = η_M/(GΔt)` (`moment_spring`, `history_spring`, `viscosity_spring`).
- [x] Shifted unknowns (§1.3, `Closure.lean`): the physical block rate is
  `x̃_b - H_b` with `x̃_b = A_b τ` (`rate_shift`, `shifted_holds`); a member
  stress is `2η_M x̃_b - 2η_M H_b + 2η_M H_j` (`member_stress_shift`).
- [x] Closure unknowns (§1.4): with secant viscosities `σ(e)/(2e)` (direct
  element) or `t/(2g(t))` (sub-branch element), vanishing closure residuals
  make the element obey its nonlinear isotropic tensor law at the physical
  state (`direct_secant`, `branch_secant`, `block_direct_closure`,
  `block_branch_closure`). Stated for one state-dependent element at the head
  of its member; requires a positive secant viscosity (so `e, t ≠ 0`).
- [x] Plastic restriction: a member's shifted stress equals its physical
  stress iff its history equals the block history (`member_shift_eq_iff`), so
  a yield condition on the shifted stress is wrong in a history-bearing block.
  The package throws for that combination (`_assert_kv_nesting_supported`,
  tested in `test_simplification_plan.jl`).
- Nonlinear correspondence is numerical: `test_elastic_history_tensor.jl`
  compares the closure path with a full-tensor reference solver (no exact
  fixtures for non-polynomial laws).

Acceptance: the reduced system is equivalent to the unreduced tensor model on
the supported domain. Met for linear elements; for state-dependent elements,
soundness of a converged solve is proved (existence is not).

Notes:

- For a composite without springs and a tensor `ε`,
  `effective_strain_rate_correction` returns a scalar zero (documented and
  tested in the package); the tensor docstring reads "the history tensor `H`".

## Step 6: Tangents and solver contract

- [x] Implicit relation `R_x x' + R_ε = 0` (`implicit_tangent`) and, for an
  invertible Jacobian, `x' = -J⁻¹ R_ε` (`implicit_tangent_solve`), the formula
  `tangent`, `tangent_block` and `tangent_tensor` evaluate.
- [x] Linear tangents: `1/A` for the root stress (`hasDerivAt_root`), `A⁻¹ I`
  for a tensor network, independent of direction and history
  (`hasFDerivAt_stress`). Julia: `tangent`, `tangent_tensor` and the decoupled
  `tangent_block` match.
- [x] Newton convergence for affine residuals: one step from any start
  (`newton_affine`); Julia solves every linear fixture in one iteration.
- Observable `solve` behavior (normalization, stopping criteria, iteration
  limit, stagnation, line search, failure reporting) stays specified by the
  package tests (`test_solver_convergence.jl`, `test_line_search_convergence.jl`);
  successful termination certifies the residual criterion only. Newton
  convergence for nonlinear laws is not proved.

## Step 7: Implementation bridge

- [x] Exact-rational tests are labelled as tests (`formal/README.md`, "Trust
  boundary").
- Not done, recorded as trust assumptions in `formal/README.md`: a Lean
  semantics of the Julia operations proved to refine the specification, and
  floating-point error bounds. The Julia/Lean link is the fixture tests
  (relative tolerance `1e-10` or tighter).

## Step 8: Material catalogue

Order: power-law viscosity → Drucker–Prager → cap plasticity → critical state →
rate-and-state friction. Per law: domain, constitutive relation, derivatives,
admissibility, dissipation; at yield surfaces and zero norms separate classical
derivatives from the AD conventions.

- [x] Power law (`PowerLaw.lean`): inverse pair on `τ, ε ≥ 0`, Julia's
  factored stress form, strict monotonicity (unique stress), dissipation,
  derivative for `τ > 0` (at `τ = 0`: zero for `n > 1`, unbounded for
  `n < 1`), positive secant viscosities (the closure hypotheses), agreement of
  `compute_viscosity` and `compute_viscosity_parallel`. Fixture:
  `power_law.tsv`.
- [x] Drucker–Prager with Duvaut–Lions regularization (`DruckerPrager.lean`):
  the closed-form multiplier is the unique solution of the regularized KKT
  conditions; overstress; nonnegative multiplier and dissipation; series with
  a dashpot has a unique stress with closed form. Fixture:
  `drucker_prager.tsv` (below and above yield).
- [x] Bug: the yield band `F > -1e-8` was absolute in the units of `F`
  (stress, stress², stress⁴), so in a small-stress or non-dimensional model an
  element below yield flowed with a negative multiplier. The band is now a
  stress-space distance `1e-8 (|τ| + |P|)` (`_isyielding`). Regression: the
  Drucker–Prager fixture solved at stress scales `1e-9`, `1`, `1e9`.
- [x] Drucker–Prager cap (`DruckerPragerCap.lean`): on the mode-switch line
  through the cap center and the junction, both modes give the same yield
  value and the same gradient `(1, -k)`, so the yield function is C¹ across
  the switch (`modes_agree`, `gradients_agree`, from `junction_on_circle`).
  Julia: values and AD gradients on both sides of the switch match.
- [x] Hyperbolic (`YieldSurfaces.lean`): within `|A|` of the Drucker–Prager
  surface (`near_drucker_prager`); tensile vertex on the surface.
- [x] Modified Cam-Clay: branches agree in value and `P`-derivative at
  `P = Pt + r`; tensile vertex, crest `(M r, Pt + r)` and compaction vertex on
  the surface. Plastic dissipation `τ ε_pl + P θ_pl` of its non-associated
  flow rule is nonnegative on and outside the surface when `N² ≤ M²`
  (`dissipation_nonneg`). Julia: flow rule and dissipation checked at sample
  points.
- [x] Rate-and-state friction (explicit state): stress and strain rate are
  inverse above the cohesion; strictly increasing (unique stress).
- Julia checks for these are numerical (transcendental functions), in
  `test_formal_correspondence.jl`.
- [x] Golchin: with the arctan argument of `A(p)` divided by `2 (Pc - Pt)`,
  both vertices `(β Pt, Pt)`, `(β Pc, Pc)` lie on the surface
  (`Golchin.vertices`); the Julia `Af` uses this denominator. Dividing by
  `2 Pc` instead misses the tensile vertex for `γ ≠ 0`, `Pt ≠ 0`
  (`Golchin.pc_denominator_tensile_vertex_iff`). Julia: vertices checked
  for several `Pt`, `γ`.
- [x] Dissipation of dilatant Drucker–Prager (`Q = |τ| - P sin ψ`):
  nonnegative on and outside the surface for `0 ≤ sin ψ ≤ sin ϕ`,
  `C cos ϕ ≥ 0`, either sign of `τ`, `P` (`dp_dilatant_dissipation_nonneg`).
  Hyperbolic: nonnegative for `0 ≤ ψ ≤ ϕ`, `cos ψ ≤ 2 cos ϕ`, `Pt ≤ 0`,
  `A ≥ 0` (`Hyperbolic.dissipation_nonneg`). Julia: flow rule and
  dissipation checked at sample points.
- [x] Flow rule sign: every plastic law yields on `|τ|`, so a negative scalar
  `ε` gives `τ → -τ` with the same `λ` and `P` (Julia test
  `test_scalar_sign_symmetry.jl`; not in Lean).
- [x] Dissipation of `DruckerPragerCap` (`DPCap.dissipation_nonneg`):
  nonnegative on and outside the surface for `0 ≤ sin ψ ≤ sin ϕ`,
  `sin ψ ≤ 1`, `-c/k < Pt ≤ 0`, in all four combinations of yield mode and
  flow-potential mode. Julia: the flow rule gives the Lean dissipation formula
  on both sides of the flow-potential switch.
- [ ] Dissipation of `Golchin` in Lean. Julia
  (`test_plastic_dissipation.jl`): nonnegative at its default shape
  parameters. Golchin dissipation is negative somewhere on the surface for
  `N > M`, for `α = 2` (even when associated, so the surface is not convex),
  and for `γ = 2` with `N ≪ M`; a theorem needs the admissible parameter
  range first.
- [x] Rate-and-state state update: `exp(update_Ω)` solves the aging law
  `dΘ/dt = V₀/L - V Θ/L` exactly at constant `V` (`RateState.theta_aging`);
  the small-step branch is its first-order expansion
  (`RateState.theta_small_step`). Julia: both branches checked. The implicit
  stress is not monotone in `ε` (falls once `V dt / L ≳ a / b` with the state
  far above steady state, even for `a > b`); documented, not formalized.

## Out of scope

Compiler and GPU verification.
