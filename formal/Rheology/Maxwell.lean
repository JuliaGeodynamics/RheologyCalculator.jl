module

public import Rheology.Materials

@[expose] public section

namespace Rheology

/-- Backward-Euler stress for a dashpot in series with one spring. -/
def maxwellStress {K : Type} [Field K] [CharZero K] (η G dt τ₀ ε : K) : K :=
  η / (η + G * dt) * (τ₀ + 2 * G * dt * ε)

def maxwellTangent {K : Type} [Field K] [CharZero K] (η G dt : K) : K :=
  2 * η * G * dt / (η + G * dt)

def maxwellResidual {K : Type} [Field K] [CharZero K] (η G dt τ₀ ε τ : K) : K :=
  τ / (2 * η) + (τ - τ₀) / (2 * G * dt) - ε

theorem maxwell_constitutive {K : Type} [Field K] [CharZero K] (η G dt τ₀ ε : K)
    (hη : η ≠ 0) (hκ : G * dt ≠ 0) (hs : η + G * dt ≠ 0) :
    maxwellResidual η G dt τ₀ ε (maxwellStress η G dt τ₀ ε) = 0 := by
  dsimp [maxwellResidual, maxwellStress]
  have hG := left_ne_zero_of_mul hκ
  have hdt := right_ne_zero_of_mul hκ
  field_simp
  ring

theorem maxwell_unique (η G dt τ₀ ε τ : ℝ)
    (hη : 0 < η) (hG : 0 < G) (hdt : 0 < dt)
    (h : maxwellResidual η G dt τ₀ ε τ = 0) :
    τ = maxwellStress η G dt τ₀ ε := by
  dsimp [maxwellResidual] at h
  dsimp [maxwellStress]
  have hs : η + G * dt ≠ 0 := ne_of_gt (by positivity)
  have hη' := ne_of_gt hη
  have hG' := ne_of_gt hG
  have hdt' := ne_of_gt hdt
  field_simp at h ⊢
  nlinarith [h]

theorem maxwell_shifted {K : Type} [Field K] [CharZero K] (η G dt τ₀ ε : K)
    (hκ : G * dt ≠ 0) (hs : η + G * dt ≠ 0) :
    maxwellStress η G dt τ₀ ε =
      maxwellTangent η G dt * (ε + τ₀ / (2 * G * dt)) := by
  dsimp [maxwellStress, maxwellTangent]
  have hG := left_ne_zero_of_mul hκ
  have hdt := right_ne_zero_of_mul hκ
  field_simp
  ring

theorem maxwell_tangent {K : Type} [NontriviallyNormedField K] [CharZero K]
    (η G dt τ₀ ε : K) :
    HasDerivAt (maxwellStress η G dt τ₀) (maxwellTangent η G dt) ε := by
  have hf : maxwellStress η G dt τ₀ =
      fun e => maxwellTangent η G dt * e + η / (η + G * dt) * τ₀ := by
    funext e
    dsimp [maxwellStress, maxwellTangent]
    ring
  rw [hf]
  exact (hasDerivAt_const_mul (x := ε) (maxwellTangent η G dt)).add_const
    (η / (η + G * dt) * τ₀)

theorem maxwell_tangent_pos (η G dt : ℝ)
    (hη : 0 < η) (hG : 0 < G) (hdt : 0 < dt) :
    0 < maxwellTangent η G dt := by
  unfold maxwellTangent
  positivity

end Rheology
