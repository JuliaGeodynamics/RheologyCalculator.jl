module

public import Mathlib.Tactic

@[expose] public section

/-!
`DruckerPrager` with Duvaut–Lions regularization viscosity `η_vp > 0`.

Yield stress `Y = P sin ϕ + C cos ϕ`, yield function `F = τ - Y`, plastic
multiplier `λ = max(F, 0) / η_vp`, deviatoric plastic strain rate `λ / 2`,
volumetric plastic strain rate `λ sin ψ`.
-/

namespace Rheology

def dpYield {K : Type} [Field K] (C sinϕ cosϕ P : K) : K := P * sinϕ + C * cosϕ

def dpLambda {K : Type} [Field K] [LinearOrder K] (ηvp F : K) : K := max F 0 / ηvp

/-- The closed-form multiplier is the unique solution of the regularized
Karush–Kuhn–Tucker conditions `λ ≥ 0`, `F - η_vp λ ≤ 0`, `λ (F - η_vp λ) = 0`. -/
theorem dp_kkt_iff (ηvp F l : ℝ) (hη : 0 < ηvp) :
    (0 ≤ l ∧ F - ηvp * l ≤ 0 ∧ l * (F - ηvp * l) = 0) ↔ l = dpLambda ηvp F := by
  unfold dpLambda
  constructor
  · rintro ⟨h0, h1, h2⟩
    rcases mul_eq_zero.1 h2 with h | h
    · subst h
      rw [max_eq_right (by nlinarith), zero_div]
    · rw [max_eq_left (by nlinarith)]
      field_simp
      linarith
  · intro h
    subst h
    rcases le_total F 0 with hF | hF
    · rw [max_eq_right hF, zero_div]
      simp [hF]
    · rw [max_eq_left hF]
      refine ⟨by positivity, ?_, ?_⟩ <;> field_simp <;> simp

/-- Above yield the stress is the yield stress plus the overstress `η_vp λ`. -/
theorem dp_overstress (ηvp τ Y : ℝ) (hη : 0 < ηvp) (hF : 0 < τ - Y) :
    τ = Y + ηvp * dpLambda ηvp (τ - Y) := by
  unfold dpLambda
  rw [max_eq_left hF.le]
  field_simp
  ring

theorem dpLambda_nonneg (ηvp F : ℝ) (hη : 0 < ηvp) : 0 ≤ dpLambda ηvp F := by
  unfold dpLambda
  have := le_max_right F 0
  positivity

/-- Dilatant flow `Q = |τ| - P sin ψ`: the plastic dissipation `λ (τ Q_τ + P Q_P)
= λ (|τ| - P sin ψ)` is nonnegative on and outside the yield surface when
`0 ≤ sin ψ ≤ sin ϕ` and `0 ≤ C cos ϕ`, for either sign of `P` and `τ`. -/
theorem dp_dilatant_dissipation_nonneg (C sinϕ cosϕ sinψ τ P l : ℝ) (hl : 0 ≤ l)
    (hψ : 0 ≤ sinψ) (hψϕ : sinψ ≤ sinϕ) (hc : 0 ≤ C * cosϕ)
    (hF : 0 ≤ |τ| - dpYield C sinϕ cosϕ P) :
    0 ≤ l * (|τ| - P * sinψ) := by
  unfold dpYield at hF
  apply mul_nonneg hl
  rcases le_total 0 P with hP | hP
  · nlinarith [mul_le_mul_of_nonneg_left hψϕ hP]
  · nlinarith [abs_nonneg τ, mul_nonneg_of_nonpos_of_nonpos hP (by linarith : -sinψ ≤ 0)]

/-- Plastic dissipation `τ λ / 2` is nonnegative for a nonnegative stress. -/
theorem dp_dissipation_nonneg (ηvp τ F : ℝ) (hη : 0 < ηvp) (hτ : 0 ≤ τ) :
    0 ≤ τ * (dpLambda ηvp F / 2) := by
  have := dpLambda_nonneg ηvp F hη
  positivity

/-- Strain rate of a dashpot `η` in series with the plastic element at stress
`τ`. -/
def dpSeriesRate {K : Type} [Field K] [LinearOrder K] (η ηvp Y τ : K) : K := τ / (2 * η) + dpLambda ηvp (τ - Y) / 2

theorem dpSeriesRate_strictMono (η ηvp Y : ℝ) (hη : 0 < η) (hvp : 0 < ηvp) :
    StrictMono (dpSeriesRate η ηvp Y) := by
  intro a b hab
  unfold dpSeriesRate dpLambda
  have h1 : a / (2 * η) < b / (2 * η) := div_lt_div_of_pos_right hab (by positivity)
  have h2 : max (a - Y) 0 / ηvp ≤ max (b - Y) 0 / ηvp :=
    div_le_div_of_nonneg_right (max_le_max (by linarith) le_rfl) hvp.le
  linarith

/-- The stress of the series composite for a prescribed strain rate `ε`: the
viscous trial stress `2ηε` below yield, otherwise
`(2ε + Y/η_vp) / (1/η + 1/η_vp)`. It exists and is unique. -/
def dpSeriesStress {K : Type} [Field K] [LinearOrder K] (η ηvp Y ε : K) : K :=
  if 2 * η * ε ≤ Y then 2 * η * ε else (2 * ε + Y / ηvp) / (1 / η + 1 / ηvp)

theorem dpSeriesStress_spec (η ηvp Y ε : ℝ) (hη : 0 < η) (hvp : 0 < ηvp) :
    dpSeriesRate η ηvp Y (dpSeriesStress η ηvp Y ε) = ε := by
  unfold dpSeriesStress dpSeriesRate dpLambda
  split_ifs with h
  · rw [max_eq_right (by linarith)]
    field_simp
    ring
  · push Not at h
    have hS : 0 < 1 / η + 1 / ηvp := by positivity
    have hF : 0 ≤ (2 * ε + Y / ηvp) / (1 / η + 1 / ηvp) - Y := by
      rw [sub_nonneg, le_div_iff₀ hS]
      have : Y < 2 * η * ε := h
      field_simp
      nlinarith
    rw [max_eq_left hF]
    field_simp
    ring

theorem dpSeriesStress_unique (η ηvp Y ε τ : ℝ) (hη : 0 < η) (hvp : 0 < ηvp)
    (h : dpSeriesRate η ηvp Y τ = ε) : τ = dpSeriesStress η ηvp Y ε :=
  (dpSeriesRate_strictMono η ηvp Y hη hvp).injective
    (h.trans (dpSeriesStress_spec η ηvp Y ε hη hvp).symm)

end Rheology
