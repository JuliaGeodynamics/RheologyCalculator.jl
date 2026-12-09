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

/-! ### Plastic dissipation

The flow potential has the same construction with `kq = sin ψ` and
`b = √(1 + kq²)`: a line of slope `kq` above the line through `(pq, 0)` and
`(pd, τd)`, a circle centered at `(pq, 0)` below it. Per unit multiplier the
plastic dissipation `2 τ ε_pl - P θ_pl` is `τ ∂Q/∂τ + P ∂Q/∂P`; the constants of
`Q` drop out. -/

/-- Center of the flow-potential circle: `pq = pd + kq τd`. -/
noncomputable def pq (kq : ℝ) : ℝ := pd k c Pt + kq * τd k c Pt

/-- `b = √(1 + kq²)`. -/
noncomputable def b (kq : ℝ) : ℝ := Real.sqrt (1 + kq ^ 2)

/-- The yield function: mode 2 on and above the switch line, mode 1 below it. -/
noncomputable def F (τ P : ℝ) : ℝ :=
  if τd k c Pt * (py k c Pt - P) ≤ τ * (py k c Pt - pd k c Pt) then mode2 k c τ P
  else mode1 k c Pt τ P

/-- Plastic dissipation per unit multiplier, `τ ∂Q/∂τ + P ∂Q/∂P`. -/
noncomputable def dissipation (kq τ P : ℝ) : ℝ :=
  if τd k c Pt * (pq k c Pt kq - P) ≤ τ * (pq k c Pt kq - pd k c Pt) then τ - kq * P
  else b kq * (τ ^ 2 + P * (P - pq k c Pt kq)) /
    Real.sqrt (τ ^ 2 + (P - pq k c Pt kq) ^ 2)

/-- `py (a - k) = a Pt + c`. -/
theorem py_mul : py k c Pt * (a k - k) = a k * Pt + c := by
  have ha := (a_pos k).ne'
  have hk : a k - k ≠ 0 := (sub_pos.2 (k_lt_a k)).ne'
  simp only [py]
  field_simp

/-- `Ry (a - k) = c + k Pt`: the cap radius is positive iff `Pt > -c/k`. -/
theorem Ry_mul : Ry k c Pt * (a k - k) = c + k * Pt := by
  have h := py_mul k c Pt
  simp only [Ry]
  linear_combination h

/-- `pd = py - k τd`. -/
theorem pd_eq : pd k c Pt = py k c Pt - k * τd k c Pt := by
  rw [τd_eq]
  simp only [pd]
  ring

/-- The plastic dissipation is nonnegative on and outside the yield surface when
`0 ≤ sin ψ ≤ sin ϕ` and the tensile strength lies between the Drucker–Prager apex
and zero, `-c/k < Pt ≤ 0`. Stated for `τ ≥ 0`; the Julia law depends on `|τ|`. -/
theorem dissipation_nonneg (kq τ P : ℝ) (hk : 0 ≤ k) (hkq : 0 ≤ kq) (hkqk : kq ≤ k)
    (hkq1 : kq ≤ 1) (hPt : Pt ≤ 0) (hcP : 0 < c + k * Pt) (hτ : 0 ≤ τ)
    (hF : 0 ≤ F k c Pt τ P) : 0 ≤ dissipation k c Pt kq τ P := by
  have ha := a_pos k
  have hak := sub_pos.2 (k_lt_a k)
  have hRy : 0 < Ry k c Pt := by
    by_contra h
    push Not at h
    nlinarith [Ry_mul k c Pt, mul_le_mul_of_nonneg_right h hak.le]
  have hc : 0 < c := by nlinarith [mul_nonpos_of_nonneg_of_nonpos hk hPt]
  have hτd : 0 < τd k c Pt := by rw [τd_eq]; exact div_pos hRy ha
  have hpyRy : py k c Pt = Ry k c Pt + Pt := by simp only [Ry]; ring
  have hpypd : py k c Pt - pd k c Pt = k * τd k c Pt := by rw [pd_eq]; ring
  have hpqpd : pq k c Pt kq - pd k c Pt = kq * τd k c Pt := by simp only [pq]; ring
  have hpq_le : pq k c Pt kq ≤ py k c Pt := by
    have : pq k c Pt kq = py k c Pt - (k - kq) * τd k c Pt := by
      simp only [pq]; rw [pd_eq]; ring
    nlinarith [mul_nonneg (sub_nonneg.2 hkqk) hτd.le]
  have hpy_le : py k c Pt ≤ c * (a k + k) := by
    have hca : c * a k ^ 2 = c * (1 + k ^ 2) := by rw [a_sq]
    by_contra h
    push Not at h
    nlinarith [py_mul k c Pt, mul_lt_mul_of_pos_right h hak,
      mul_nonneg ha.le (neg_nonneg.2 hPt)]
  by_cases hy : τd k c Pt * (py k c Pt - P) ≤ τ * (py k c Pt - pd k c Pt)
  · -- yield mode 2: `τ ≥ k P + c`
    simp only [F, hy, ↓reduceIte, mode2] at hF
    by_cases hf : τd k c Pt * (pq k c Pt kq - P) ≤ τ * (pq k c Pt kq - pd k c Pt)
    · simp only [dissipation, hf, ↓reduceIte]
      rcases le_total 0 P with hP | hP
      · nlinarith [mul_nonneg (sub_nonneg.2 hkqk) hP]
      · nlinarith [mul_nonneg hkq (neg_nonneg.2 hP)]
    · simp only [dissipation, hf, ↓reduceIte]
      push Not at hf
      rw [hpqpd] at hf
      have hyq : 0 < pq k c Pt kq - P := by
        by_contra h
        push Not at h
        nlinarith [mul_nonneg (mul_nonneg hτ hkq) hτd.le, mul_nonpos_of_nonneg_of_nonpos hτd.le h]
      refine div_nonneg (mul_nonneg (Real.sqrt_nonneg _) ?_) (Real.sqrt_nonneg _)
      rcases le_total P 0 with hP | hP
      · nlinarith [mul_nonneg (neg_nonneg.2 hP) hyq.le, sq_nonneg τ]
      · have hkpc : 0 ≤ k * P + c := by nlinarith [mul_nonneg hk hP]
        have hA : a k ^ 2 * P ^ 2 = (1 + k ^ 2) * P ^ 2 := by rw [a_sq]
        nlinarith [mul_le_mul (show k * P + c ≤ τ by linarith) (show k * P + c ≤ τ by linarith) hkpc hτ,
          mul_le_mul_of_nonneg_left (hpq_le.trans hpy_le) hP, sq_nonneg (a k * P - c),
          mul_nonneg (mul_nonneg hc.le hP) (add_nonneg ha.le hk)]
  · -- yield mode 1: outside the cap circle, left of the cap center
    simp only [F, hy, ↓reduceIte, mode1] at hF
    push Not at hy
    rw [hpypd] at hy
    have hx : 0 < py k c Pt - P := by
      by_contra h
      push Not at h
      nlinarith [mul_nonneg (mul_nonneg hτ hk) hτd.le, mul_nonpos_of_nonneg_of_nonpos hτd.le h]
    have hs := Real.sq_sqrt (show 0 ≤ τ ^ 2 + (P - py k c Pt) ^ 2 by positivity)
    have hsR : Ry k c Pt ≤ Real.sqrt (τ ^ 2 + (P - py k c Pt) ^ 2) := by nlinarith
    have hcirc : Ry k c Pt ^ 2 ≤ τ ^ 2 + (P - py k c Pt) ^ 2 := by
      nlinarith [mul_le_mul hsR hsR hRy.le (hRy.le.trans hsR)]
    by_cases hf : τd k c Pt * (pq k c Pt kq - P) ≤ τ * (pq k c Pt kq - pd k c Pt)
    · simp only [dissipation, hf, ↓reduceIte]
      have hsum : Ry k c Pt ≤ τ + (py k c Pt - P) := by nlinarith [mul_nonneg hτ hx.le]
      have hkpy : kq * py k c Pt = kq * Ry k c Pt + kq * Pt := by rw [hpyRy]; ring
      nlinarith [mul_le_mul_of_nonneg_left hsum hkq, mul_nonneg (sub_nonneg.2 hkq1) hτ,
        mul_nonneg hkq (neg_nonneg.2 hPt)]
    · simp only [dissipation, hf, ↓reduceIte]
      push Not at hf
      rw [hpqpd] at hf
      have hyq : 0 < pq k c Pt kq - P := by
        by_contra h
        push Not at h
        nlinarith [mul_nonneg (mul_nonneg hτ hkq) hτd.le, mul_nonpos_of_nonneg_of_nonpos hτd.le h]
      refine div_nonneg (mul_nonneg (Real.sqrt_nonneg _) ?_) (Real.sqrt_nonneg _)
      rcases le_total P 0 with hP | hP
      · nlinarith [mul_nonneg (neg_nonneg.2 hP) hyq.le, sq_nonneg τ]
      · have key : ∀ R y : ℝ, y = R + Pt → (P - Pt) * (R + y - P) = R ^ 2 - (P - y) ^ 2 := by
          intro R y h; subst h; ring
        have hid := key _ _ hpyRy
        have hm := mul_le_mul (show P ≤ P - Pt by linarith only [hPt])
          (show pq k c Pt kq - P ≤ Ry k c Pt + py k c Pt - P by linarith only [hpq_le, hRy]) hyq.le
          (by linarith only [hPt, hP] : (0 : ℝ) ≤ P - Pt)
        linear_combination hcirc + hm + hid

end DPCap

end Rheology
