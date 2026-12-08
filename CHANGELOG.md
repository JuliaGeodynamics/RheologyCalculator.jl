# Changelog

## Unreleased

### Changed (results)

- Elastic history in `ParallelModel` blocks is carried as a tensor. The global
  deviatoric equation is posed on the second invariant of the assembled strain
  rate `ε + H`, where `H` is the history tensor of
  `effective_strain_rate_correction`. Previously the block terms entered as a
  sum of invariants, which was wrong for histories not coaxial with `ε` and
  had the wrong sign after a load reversal. Results change for tensor-`ε`
  models with springs in blocks; scalar-`ε` results and models whose springs
  are all outer-series leafs are unchanged.
- Each spring of a sub-branch is weighted by its own modulus, so sub-branches
  with several springs of different stiffness give correct results.
- Spring stresses inside blocks are recovered as full tensors, not rebuilt
  coaxial with `ε + H`. `elastic_stress_history_2D/3D(c, x, ε, τ0, others)`
  return them.
- Elements whose viscosity depends on the state (for example
  `PowerLawViscosity`) inside a block that carries elastic history are
  evaluated at their physical strain rate or stress. Such blocks add closure
  unknowns to the solver vector, listed by `x_keys` as `:εII_block` and
  `:τII_subbranch`. Models without such elements keep their layout.
- `component_partition` and `dissipation_partition` evaluate block elements at
  the physical block strain rate and sub-branch stresses.
- `initial_guess_x` evaluates element laws at |τ| and |ε| and gives the
  deviatoric estimates the sign of a scalar `ε`. A negative scalar `ε` no
  longer throws a `DomainError` for fractional power laws.
- `BulkElasticity` and `BulkViscosity` are rigid in series deviatoric
  aggregates (`compute_viscosity_series` is `Inf`), as they have no deviatoric
  strain rate. With `τ0` supplied, a model with a `BulkElasticity` in the outer
  series or a bulk element in a block sub-branch previously gave `NaN`, or
  threw on a zero Kelvin-Voigt viscosity.
- A plastic element counts as yielding within a band below its yield surface
  that is a distance in stress space relative to the state, `1e-8 (|τ| + |P|)`,
  instead of the absolute `F > -1e-8`, which depended on the units of `F`
  (stress for Drucker-Prager, stress² or stress⁴ for the critical-state models)
  and on the stress scale. In a non-dimensional or small-stress model, an element below
  yield could previously flow with a negative plastic multiplier.
- A series `DruckerPrager` element has plastic strain rate `λ/2`. In a model
  that also holds a `ParallelModel`, it was `(λ - ε_b)/2`, with `ε_b` the
  strain-rate unknown of a parallel block, so stress and `λ` were wrong
  (for example a Burgers model with a Drucker-Prager element).
- `DruckerPrager` yields on `|τ|` and its plastic strain rate takes the sign of
  `τ`, so a negative scalar `ε` yields like a positive one. Previously it never
  yielded under a negative scalar `ε`. `DruckerPragerCap` and `Golchin`
  likewise evaluate their yield and flow functions at `|τ|`; a negative scalar
  `ε` previously gave a different stress magnitude, pressure and plastic
  multiplier. Tensor results are unchanged.
- `Golchin`: the arctan argument of the shape function `A(p)` is divided by
  `2 (Pc - Pt)` instead of `2 Pc`, so the yield surface passes through
  `(β Pt, Pt)` and `(β Pc, Pc)`. With `Pt ≠ 0` and `γ ≠ 0` (the defaults),
  the tensile vertex was off the surface and results change.
- The second invariant has a finite zero Hessian at a zero tensor under nested
  `ForwardDiff` differentiation; it was `NaN`.
- A composite without springs accepts `τ0 = ()`; elements that do not use a
  history field no longer read its first entry.

### Added

- A non-dilatant `DruckerPrager` element with `η_vp > 0` may sit in a series
  sub-branch of a `ParallelModel` that carries elastic history (for example
  `P(η, S(DruckerPrager, G))`). Its yield condition reads the physical
  sub-branch stress through the `:τII_subbranch` closure unknown. A plastic
  element directly in such a block, or another plastic law in its sub-branch,
  still throws.
- `elastic_stress_history(c, x, ε, τ0, others)`: dimension-agnostic history
  update, one tensor (or signed scalar) per spring.
- `compute_stress_elastic(c, x, ε, others)`: invariants of the recovered spring
  stresses.
- `effective_strain_rate_correction(c, x, ε, others)`: the history tensor at a
  solver vector.
- `viscosity_depends_on_state(r)`: trait that decides which elements of a block
  need closure unknowns. It defaults to `true`; a user rheology whose viscosity
  is independent of the stress and strain rate may return `false`.

### Breaking

- A composite with more than one plastic element throws an `ArgumentError`.
  Every plastic multiplier is the argument `λ`, so such models read one
  element's multiplier for another and gave wrong stresses without warning.
- `compute_stress_elastic(c, x, others)` and `elastic_stress_history_2D/3D(c,
  τII, ε, τ0, others)` throw for a composite with springs inside blocks and a
  tensor history, since those spring stresses depend on `ε`; use the forms
  that take `x` and `ε`.
- `effective_strain_rate_correction(c, ε, τ0, others)` throws when a block that
  carries elastic history holds an element whose viscosity depends on the
  state; use the form that takes the solver vector `x`.
- Composites whose blocks carry elastic history and nest a composite inside a
  sub-branch, or hold a plastic element, throw an error. A plastic element in
  such a block yielded on the history-free stress and ignored the block's
  backstresses.
- The solver vector of a model with a state-dependent element in a block that
  carries elastic history has extra entries.
