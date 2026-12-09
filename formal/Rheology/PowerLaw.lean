module

public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.Tactic

@[expose] public section

/-!
`PowerLawViscosity`: strain rate `ε = τⁿ / (2η)`, stress `τ = (2ηε)^(1/n)`, on
the domain `τ, ε ≥ 0` (invariants) with `η, n > 0`.
-/

namespace Rheology

/-- Julia: `compute_strain_rate(::PowerLawViscosity; τ)`. -/
noncomputable def plRate (η n τ : ℝ) : ℝ := τ ^ n / (2 * η)

/-- Julia: `compute_stress(::PowerLawViscosity; ε)`. -/
noncomputable def plStress (η n ε : ℝ) : ℝ := (2 * η * ε) ^ (1 / n)

/-- The exported exact form: an integer exponent. -/
def plRateNat {K : Type} [Field K] (η τ : K) (n : ℕ) : K := τ ^ n / (2 * η)

theorem plRate_natCast (η τ : ℝ) (n : ℕ) : plRate η n τ = plRateNat η τ n := by
  simp [plRate, plRateNat, Real.rpow_natCast]

/-- Julia evaluates the stress as `ε^(1/n) (2η)^(1/n)`. -/
theorem plStress_julia (η n ε : ℝ) (hη : 0 ≤ η) (hε : 0 ≤ ε) :
    plStress η n ε = ε ^ (1 / n) * (2 * η) ^ (1 / n) := by
  rw [plStress, mul_comm (2 * η) ε, Real.mul_rpow hε (by positivity)]

theorem plStress_rate (η n τ : ℝ) (hη : 0 < η) (hn : 0 < n) (hτ : 0 ≤ τ) :
    plStress η n (plRate η n τ) = τ := by
  have : 2 * η * (τ ^ n / (2 * η)) = τ ^ n := by field_simp
  rw [plStress, plRate, this, one_div, Real.rpow_rpow_inv hτ hn.ne']

theorem plRate_stress (η n ε : ℝ) (hη : 0 < η) (hn : 0 < n) (hε : 0 ≤ ε) :
    plRate η n (plStress η n ε) = ε := by
  rw [plRate, plStress, one_div, Real.rpow_inv_rpow (by positivity) hn.ne']
  field_simp

/-- The strain rate increases strictly with the stress, so the stress for a
given strain rate is unique. -/
theorem plRate_strictMonoOn (η n : ℝ) (hη : 0 < η) (hn : 0 < n) :
    StrictMonoOn (plRate η n) (Set.Ici 0) := by
  intro a ha b _ hab
  exact div_lt_div_of_pos_right (Real.rpow_lt_rpow ha hab hn) (by positivity)

theorem pl_dissipation_nonneg (η n τ : ℝ) (hη : 0 < η) (hτ : 0 ≤ τ) :
    0 ≤ τ * plRate η n τ := by
  unfold plRate
  have := Real.rpow_nonneg hτ n
  positivity

/-- The secant viscosity of a sub-branch element, `t / (2 g t)`, is positive at
a positive stress: the hypothesis of `branch_secant`. -/
theorem pl_branch_secant_pos (η n t : ℝ) (hη : 0 < η) (ht : 0 < t) :
    0 < t / (2 * plRate η n t) := by
  unfold plRate
  have := Real.rpow_pos_of_pos ht n
  positivity

/-- The secant viscosity of a direct element, `σ e / (2 e)`, is positive at a
positive strain rate: the hypothesis of `direct_secant`. -/
theorem pl_direct_secant_pos (η n e : ℝ) (hη : 0 < η) (he : 0 < e) :
    0 < plStress η n e / (2 * e) := by
  unfold plStress
  have := Real.rpow_pos_of_pos (by positivity : 0 < 2 * η * e) (1 / n)
  positivity

/-- `compute_viscosity` (from the strain rate) and `compute_viscosity_parallel`
(from the stress) agree at corresponding states. -/
theorem pl_secants_agree (η n e : ℝ) (hη : 0 < η) (hn : 0 < n) (he : 0 ≤ e) :
    plStress η n e / (2 * e) = plStress η n e / (2 * plRate η n (plStress η n e)) := by
  rw [plRate_stress η n e hη hn he]

/-- Tangent away from zero stress. At `τ = 0` the derivative is `0` for
`n > 1` and unbounded for `n < 1`. -/
theorem pl_hasDerivAt (η n τ : ℝ) (hτ : 0 < τ) :
    HasDerivAt (plRate η n) (n * τ ^ (n - 1) / (2 * η)) τ := by
  exact (Real.hasDerivAt_rpow_const (Or.inl hτ.ne')).div_const (2 * η)

end Rheology
