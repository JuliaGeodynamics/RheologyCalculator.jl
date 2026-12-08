module

public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Tactic

@[expose] public section

/-!
`DruckerPragerCap` (Popov et al., 2025): a Drucker–Prager line (mode 2)
joined to a circular tensile cap (mode 1). With `k = sin ϕ`, `c = C cos ϕ`,
`a = √(1 + k²)` and tensile strength `Pt`, the constructor sets

    py = (Pt + c/a) / (1 - k/a),  Ry = py - Pt,
    pd = py - Ry k / a,           τd = k pd + c,

and the mode switches on the line `τ (py - pd) = τd (py - P)` through the cap
center `(py, 0)` and the junction `(pd, τd)`. On that line both modes give the
same yield-function value and the same gradient `(1, -k)` in `(τ, P)`: the yield
function is continuously differentiable across the switch, not only its zero
level set.
-/

namespace Rheology

namespace DPCap

variable (k c Pt : ℝ)

noncomputable def a : ℝ := Real.sqrt (1 + k ^ 2)
noncomputable def py : ℝ := (Pt + c / a k) / (1 - k / a k)
noncomputable def Ry : ℝ := py k c Pt - Pt
noncomputable def pd : ℝ := py k c Pt - Ry k c Pt * k / a k
noncomputable def τd : ℝ := k * pd k c Pt + c

/-- Mode 2 (shear): `F = τ - k P - c`. -/
def mode2 (τ P : ℝ) : ℝ := τ - k * P - c

/-- Mode 1 (tensile cap): `F = a (√(τ² + (P - py)²) - Ry)`. -/
noncomputable def mode1 (τ P : ℝ) : ℝ := a k * (Real.sqrt (τ ^ 2 + (P - py k c Pt) ^ 2) - Ry k c Pt)

theorem a_pos : 0 < a k := Real.sqrt_pos.2 (by positivity)

theorem a_sq : a k ^ 2 = 1 + k ^ 2 := Real.sq_sqrt (by positivity)

theorem k_lt_a : k < a k := by
  by_contra hc
  push Not at hc
  have ha := a_pos k
  nlinarith [a_sq k, mul_le_mul hc hc ha.le (ha.le.trans hc)]

/-- `a Ry = k py + c`. -/
theorem a_Ry : a k * Ry k c Pt = k * py k c Pt + c := by
  have ha := (a_pos k).ne'
  have hk : a k - k ≠ 0 := (sub_pos.2 (k_lt_a k)).ne'
  simp only [Ry, py]
  field_simp
  ring

/-- `τd = Ry / a`. -/
theorem τd_eq : τd k c Pt = Ry k c Pt / a k := by
  have ha := (a_pos k).ne'
  have h := a_Ry k c Pt
  have hsq := a_sq k
  simp only [τd, pd]
  field_simp
  linear_combination (-(a k)) * h + Ry k c Pt * hsq

/-- The junction `(pd, τd)` lies on the cap circle: `τd² + (pd - py)² = Ry²`. -/
theorem junction_on_circle : τd k c Pt ^ 2 + (pd k c Pt - py k c Pt) ^ 2 = Ry k c Pt ^ 2 := by
  have ha := (a_pos k).ne'
  have hsq := a_sq k
  rw [τd_eq]
  simp only [pd]
  field_simp
  rw [hsq]
  ring

/-- On the switch line `(P, τ) = (py, 0) + s (pd - py, τd)`, `s ≥ 0`, both modes
give the same value (`Ry ≥ 0`, i.e. `py ≥ Pt`). -/
theorem modes_agree (s : ℝ) (hs : 0 ≤ s) (hR : 0 ≤ Ry k c Pt) :
    mode1 k c Pt (s * τd k c Pt) (py k c Pt + s * (pd k c Pt - py k c Pt)) =
      mode2 k c (s * τd k c Pt) (py k c Pt + s * (pd k c Pt - py k c Pt)) := by
  have hcirc := junction_on_circle k c Pt
  have hroot : Real.sqrt ((s * τd k c Pt) ^ 2 +
      (py k c Pt + s * (pd k c Pt - py k c Pt) - py k c Pt) ^ 2) = s * Ry k c Pt := by
    rw [show (s * τd k c Pt) ^ 2 + (py k c Pt + s * (pd k c Pt - py k c Pt) - py k c Pt) ^ 2 =
      (s * Ry k c Pt) ^ 2 by linear_combination s ^ 2 * hcirc]
    exact Real.sqrt_sq (mul_nonneg hs hR)
  have hτ := τd_eq k c Pt
  have haR := a_Ry k c Pt
  have ha := (a_pos k).ne'
  have hsq := a_sq k
  simp only [mode1, mode2, hroot]
  simp only [pd]
  rw [hτ]
  field_simp
  linear_combination (-(a k)) * haR + Ry k c Pt * s * hsq

/-- The gradient of mode 1 at a point `s > 0` of the switch line equals the
constant gradient `(1, -k)` of mode 2. -/
theorem gradients_agree (s : ℝ) (hs : 0 < s) (hR : 0 < Ry k c Pt) :
    let τ := s * τd k c Pt
    let P := py k c Pt + s * (pd k c Pt - py k c Pt)
    let R := Real.sqrt (τ ^ 2 + (P - py k c Pt) ^ 2)
    a k * τ / R = 1 ∧ a k * (P - py k c Pt) / R = -k := by
  intro τ P R
  have hcirc := junction_on_circle k c Pt
  have hR' : R = s * Ry k c Pt := by
    show Real.sqrt _ = _
    rw [show (s * τd k c Pt) ^ 2 + (py k c Pt + s * (pd k c Pt - py k c Pt) - py k c Pt) ^ 2 =
      (s * Ry k c Pt) ^ 2 by linear_combination s ^ 2 * hcirc]
    exact Real.sqrt_sq (by positivity)
  have ha := (a_pos k).ne'
  have hτ := τd_eq k c Pt
  rw [hR']
  refine ⟨?_, ?_⟩
  · show a k * (s * τd k c Pt) / (s * Ry k c Pt) = 1
    rw [hτ]
    field_simp
  · show a k * (py k c Pt + s * (pd k c Pt - py k c Pt) - py k c Pt) / (s * Ry k c Pt) = -k
    simp only [pd]
    field_simp
    ring

end DPCap

end Rheology
