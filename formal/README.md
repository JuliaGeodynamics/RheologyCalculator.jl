# Lean specification

Lean 4 + mathlib proofs of the mathematics that RheologyCalculator.jl implements.
The proofs are about real (or field-valued) formulas, not about the Julia code.
The link to Julia is a test: `Export.lean` evaluates the proved definitions in
exact rational arithmetic and writes `fixtures/*.tsv`;
`test/test_formal_correspondence.jl` checks the package against those values.
The Julia package is therefore *tested against* a formal specification, not
formally verified.

## Commands

Run from this directory:

```sh
lake exe cache get              # prebuilt mathlib
lake build                      # check all proofs (warnings, including `sorry`, are errors)
lake env lean Audit.lean        # reject axioms other than propext, Classical.choice, Quot.sound
lake exe export                 # regenerate fixtures/; CI fails if they change
```

`Audit.lean` must `import all` every `Rheology.*` module; it errors on a module
that is missing.

## Coverage

| Julia | Lean | Theorems |
|---|---|---|
| `second_invariant`, `_second_invariant_squared` (2D, 3D Voigt) | `Tensor.lean` | `tensor2D_formula`, `tensor3D_formula`, `*_nonneg`, `*_scale`, `invariant*_sq` |
| `second_invariant_value(::Number)` (signed scalar) | `Tensor.lean` | `scalarInvariant_signed` |
| `LinearViscosity` stress/strain rate | `Materials.lean` | `viscous_inverse`, `viscous_dissipation_nonneg`, `viscous_tangent` |
| `SeriesModel(LinearViscosity, IncompressibleElasticity)`: `solve`, `tangent`, `elastic_stress_history` | `Maxwell.lean` | `maxwell_constitutive`, `maxwell_unique`, `maxwell_shifted`, `maxwell_tangent`, `maxwell_tangent_pos` |
| tensor `solve`, `effective_strain_rate_correction` (`H`), `elastic_stress_history` for linear trees with non-coaxial spring histories | `History.lean` | `holds_iff_historyFree`, `stress_coaxial`, `reduction`, `stress_historyFree_scalar`; explicit `η*`/`η_KV` form of `H`: `history_seriesOf`, `history_parallelOf`, `viscosity_parallelOf`, `moment_spring` |
| closure unknowns of history-bearing blocks (state-dependent elements, secant evaluation), plastic restriction | `Closure.lean` | `rate_shift`, `member_stress_shift`, `block_direct_closure`, `block_branch_closure`, `member_shift_eq_iff`; numerical check against a full-tensor reference in `test/test_elastic_history_tensor.jl` |
| scalar `solve` and `elastic_stress_history` for any tree of `SeriesModel`/`ParallelModel` with linear dashpots and springs | `Network.lean` | `compliance_pos`, `holds_iff`, `holds_stress_iff`, `leafStates_valid` |
| `generate_equations` (indices, parent, children), `compute_residual` for linear composites without elastic history | `Equations.lean` | `selfs_root`, `parent_lt_self`, `sound`, `sound_root`, `exists_root` |
| volumetric equations (second pass, pressure unknowns, bulk elements) | `Equations.lean` | `negative_nonDeg`, `exists_root_two`, `sound_two` |
| n-ary composites versus binary networks | `Encoding.lean` | `toNet_law`, `toNet_stress` |
| `tangent`, `tangent_block`, `tangent_tensor`; Newton iteration count for linear models | `Tangent.lean` | `implicit_tangent`, `implicit_tangent_solve`, `hasDerivAt_root`, `hasFDerivAt_stress`, `newton_affine` |
| `PowerLawViscosity` | `PowerLaw.lean` | `plStress_rate`, `plRate_stress`, `plStress_julia`, `plRate_strictMonoOn`, `pl_branch_secant_pos`, `pl_direct_secant_pos`, `pl_secants_agree`, `pl_hasDerivAt` |
| `DruckerPrager` (Duvaut–Lions), in series with a dashpot | `DruckerPrager.lean` | `dp_kkt_iff`, `dp_overstress`, `dp_dissipation_nonneg`, `dp_dilatant_dissipation_nonneg`, `dpSeriesStress_spec`, `dpSeriesStress_unique` |
| `DruckerPragerCap` yield function across the mode switch; plastic dissipation | `DruckerPragerCap.lean` | `junction_on_circle`, `modes_agree`, `gradients_agree`, `DPCap.dissipation_nonneg` |
| `Hyperbolic`, `ModCamClay`, `Golchin` yield functions; `RateStateFriction` (explicit state, state update) | `YieldSurfaces.lean` | `Hyperbolic.near_drucker_prager`, `Hyperbolic.tensile_vertex`, `ModCamClay.branches_agree`, `ModCamClay.crest`, `ModCamClay.compaction_vertex`, `ModCamClay.dissipation_nonneg`, `Hyperbolic.dissipation_nonneg`, `Golchin.vertices`, `Golchin.pc_denominator_tensile_vertex_iff`, `RateState.stress_rate`, `RateState.rate_stress`, `RateState.rate_strictMonoOn`, `RateState.theta_aging`, `RateState.theta_small_step` |

`Net` offsets live in any real vector space, so the same theorems cover scalars
and Voigt tensors.

Not covered: existence of a root for state-dependent elements (proved for
linear elements, `exists_root`), the zero-invariant case of the secant closure,
state-dependent elements of the outer series, plastic elements inside
composites other than a dashpot series, the flow rule and dissipation of
`Golchin`, the implicit rate-and-state solve, and Newton
convergence for nonlinear laws.

## Trust boundary

The proofs are about the Lean definitions. The Julia package is linked to them
only by `test/test_formal_correspondence.jl`, which compares Julia results with
exact rational values computed from the same definitions (`lake exe export`),
to a relative tolerance of `1e-10` or tighter. There is no Lean semantics of
the Julia code and no floating-point error bound: agreement on the fixtures is
tested, not proved.
