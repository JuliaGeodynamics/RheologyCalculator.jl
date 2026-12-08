module

public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Tactic

@[expose] public section

namespace Rheology

def viscousStress {K : Type} [Field K] [CharZero K] (η ε : K) : K := 2 * η * ε
def viscousRate {K : Type} [Field K] [CharZero K] (η τ : K) : K := τ / (2 * η)

theorem viscous_inverse {K : Type} [Field K] [CharZero K] (η ε : K) (hη : η ≠ 0) :
    viscousRate η (viscousStress η ε) = ε := by
  dsimp [viscousRate, viscousStress]
  field_simp

theorem viscous_dissipation_nonneg (η ε : ℝ) (hη : 0 ≤ η) :
    0 ≤ 2 * viscousStress η ε * ε := by
  dsimp [viscousStress]
  nlinarith [mul_nonneg hη (sq_nonneg ε)]

theorem viscous_tangent {K : Type} [NontriviallyNormedField K] [CharZero K] (η ε : K) :
    HasDerivAt (viscousStress η) (2 * η) ε := by
  unfold viscousStress
  exact hasDerivAt_const_mul (x := ε) (2 * η)

end Rheology
