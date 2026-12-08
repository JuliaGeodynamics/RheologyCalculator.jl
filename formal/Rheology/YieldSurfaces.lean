module

public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Analysis.SpecialFunctions.Arsinh
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
public import Mathlib.Tactic

@[expose] public section

/-!
Yield surfaces of `Hyperbolic`, `ModCamClay` and `Golchin`, and the `RateStateFriction`
law (explicit state).
-/

namespace Rheology

/-! ### Hyperbolic (Abbo & Sloan) -/

namespace Hyperbolic

/-- `F = √(τ² + A²) - (P sin ϕ + C cos ϕ)` with `A = C cos ϕ + Pt sin ϕ`. -/
noncomputable def F (C cosϕ sinϕ Pt τ P : ℝ) : ℝ :=
  Real.sqrt (τ ^ 2 + (C * cosϕ + Pt * sinϕ) ^ 2) - (P * sinϕ + C * cosϕ)

/-- The surface lies within `|A|` of the Drucker–Prager surface `|τ| - Y`. -/
theorem near_drucker_prager (C cosϕ sinϕ Pt τ P : ℝ) :
    |τ| - (P * sinϕ + C * cosϕ) ≤ F C cosϕ sinϕ Pt τ P ∧
      F C cosϕ sinϕ Pt τ P ≤ |τ| - (P * sinϕ + C * cosϕ) + |C * cosϕ + Pt * sinϕ| := by
  set A := C * cosϕ + Pt * sinϕ
  have h1 : |τ| ≤ Real.sqrt (τ ^ 2 + A ^ 2) := by
    rw [← Real.sqrt_sq_eq_abs]
    exact Real.sqrt_le_sqrt (by nlinarith [sq_nonneg A])
  have h2 : Real.sqrt (τ ^ 2 + A ^ 2) ≤ |τ| + |A| := by
    rw [Real.sqrt_le_left (by positivity)]
    nlinarith [sq_abs τ, sq_abs A, abs_nonneg τ, abs_nonneg A]
  unfold F
  constructor <;> linarith

/-- With `A ≥ 0` the tensile vertex `(τ, P) = (0, Pt)` is on the surface. -/
theorem tensile_vertex (C cosϕ sinϕ Pt : ℝ) (hA : 0 ≤ C * cosϕ + Pt * sinϕ) :
    F C cosϕ sinϕ Pt 0 Pt = 0 := by
  unfold F
  rw [show (0 : ℝ) ^ 2 + (C * cosϕ + Pt * sinϕ) ^ 2 = (C * cosϕ + Pt * sinϕ) ^ 2 by ring,
    Real.sqrt_sq hA]
  ring

/-- Plastic dissipation `λ (τ Q_τ + P Q_P)` of `Q = √(τ² + Aψ²) - (P sin ψ + C cos ψ)`,
`Aψ = C cos ψ + Pt sin ψ`. -/
noncomputable def dissipation (C cosψ sinψ Pt l τ P : ℝ) : ℝ :=
  l * (τ * (τ / Real.sqrt (τ ^ 2 + (C * cosψ + Pt * sinψ) ^ 2)) + P * -sinψ)

/-- Dissipation is nonnegative on and outside the yield surface for
`0 ≤ ψ ≤ ϕ` (as `sin ψ ≤ sin ϕ`, `cos ϕ ≤ cos ψ`), `cos ψ ≤ 2 cos ϕ`
(`ϕ ≤ 60°` suffices), `Pt ≤ 0`, `C ≥ 0` and `Aϕ ≥ 0`. -/
theorem dissipation_nonneg (C cosϕ sinϕ cosψ sinψ Pt l τ P : ℝ) (hl : 0 ≤ l)
    (hC : 0 ≤ C) (hcϕ : 0 ≤ cosϕ) (hψ : 0 ≤ sinψ) (hψϕ : sinψ ≤ sinϕ)
    (hcψ : cosϕ ≤ cosψ) (hc2 : cosψ ≤ 2 * cosϕ) (hPt : Pt ≤ 0)
    (hA : 0 ≤ C * cosϕ + Pt * sinϕ) (hF : 0 ≤ F C cosϕ sinϕ Pt τ P) :
    0 ≤ dissipation C cosψ sinψ Pt l τ P := by
  unfold dissipation
  apply mul_nonneg hl
  set Aψ := C * cosψ + Pt * sinψ
  set s := Real.sqrt (τ ^ 2 + Aψ ^ 2)
  have hs : 0 ≤ s := Real.sqrt_nonneg _
  have hs2 : s ^ 2 = τ ^ 2 + Aψ ^ 2 := Real.sq_sqrt (by positivity)
  have hτs : τ * (τ / s) = τ ^ 2 / s := by ring
  rw [hτs]
  rcases le_total P 0 with hP | hP
  · have : 0 ≤ τ ^ 2 / s := by positivity
    nlinarith [mul_nonneg_of_nonpos_of_nonpos hP (by linarith : -sinψ ≤ 0)]
  set k := C * cosϕ
  set a := P * sinψ
  set b := P * sinϕ
  have hk : 0 ≤ k := mul_nonneg hC hcϕ
  have ha : 0 ≤ a := mul_nonneg hP hψ
  have hab : a ≤ b := mul_le_mul_of_nonneg_left hψϕ hP
  have hAψ0 : 0 ≤ Aψ := by
    have h1 : C * cosϕ ≤ C * cosψ := mul_le_mul_of_nonneg_left hcψ hC
    have h2 : Pt * sinϕ ≤ Pt * sinψ := mul_le_mul_of_nonpos_left hψϕ hPt
    linarith
  have hAψ2 : Aψ ≤ 2 * k := by
    have h1 : C * cosψ ≤ C * (2 * cosϕ) := mul_le_mul_of_nonneg_left hc2 hC
    have h2 : Pt * sinψ ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hPt hψ
    simp only [Aψ, k]; nlinarith
  -- `F ≥ 0` gives `τ² ≥ b² + 2 b k` (as `Aϕ ≤ k`).
  have hu : b ^ 2 + 2 * b * k ≤ τ ^ 2 := by
    unfold F at hF
    have hAϕ : C * cosϕ + Pt * sinϕ ≤ k := by
      have : Pt * sinϕ ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hPt (by linarith)
      simp only [k]; linarith
    have hsq := Real.sq_sqrt (by positivity : (0 : ℝ) ≤ τ ^ 2 + (C * cosϕ + Pt * sinϕ) ^ 2)
    have hb : 0 ≤ b + k := by have : 0 ≤ b := le_trans ha hab; linarith
    have h1 : (b + k) ^ 2 ≤ τ ^ 2 + (C * cosϕ + Pt * sinϕ) ^ 2 := by
      rw [← hsq]; exact pow_le_pow_left₀ hb (by simp only [b, k] at *; linarith) 2
    nlinarith [sq_nonneg (C * cosϕ + Pt * sinϕ), mul_le_mul hAϕ hAϕ hA hk]
  rcases hs.eq_or_lt with h0 | hpos
  · -- `s = 0` forces `τ = 0`, hence `b = 0` and `a = 0`.
    have hτ : τ ^ 2 = 0 := by nlinarith [sq_nonneg Aψ, sq_nonneg τ]
    have : a = 0 := by nlinarith [le_trans ha hab]
    rw [← h0, div_zero]; simp only [a] at this; nlinarith
  · have key : a ^ 2 * s ^ 2 ≤ (τ ^ 2) ^ 2 := by
      rw [hs2]
      have e1 : 2 * b * k ≤ τ ^ 2 - a ^ 2 := by nlinarith [mul_le_mul hab hab ha (le_trans ha hab)]
      have e2 : 2 * b * k ≤ τ ^ 2 := by nlinarith
      have e3 : 0 ≤ 2 * b * k := by nlinarith [le_trans ha hab]
      have e4 : a ^ 2 * Aψ ^ 2 ≤ b ^ 2 * (2 * k) ^ 2 := by
        apply mul_le_mul (pow_le_pow_left₀ ha hab 2) (pow_le_pow_left₀ hAψ0 hAψ2 2)
          (by positivity) (by positivity)
      nlinarith [mul_le_mul e2 e1 e3 (by nlinarith)]
    rw [← mul_pow] at key
    have h1 : a * s ≤ τ ^ 2 :=
      (pow_le_pow_iff_left₀ (by positivity) (by positivity) two_ne_zero).mp key
    have h2 : a ≤ τ ^ 2 / s := (le_div_iff₀ hpos).mpr h1
    simp only [a] at h2
    linarith

end Hyperbolic

/-! ### Modified Cam-Clay -/

namespace ModCamClay

/-- `F = (P - Pt - r)² / b + (τ / M)² - r²`, `b = 1` on the tensile side
`P < Pt + r`, `b = β` on the compaction side. -/
noncomputable def F (M r β Pt τ P : ℝ) : ℝ :=
  (if P < Pt + r then 1 else β)⁻¹ * (P - Pt - r) ^ 2 + (τ / M) ^ 2 - r ^ 2

/-- The two branches agree at `P = Pt + r` for every `τ`, and so do their
`P`-derivatives `2 (P - Pt - r) / b` (both zero): `F` is continuously
differentiable across the branch switch. -/
theorem branches_agree (M r β Pt τ : ℝ) :
    (1 : ℝ)⁻¹ * (Pt + r - Pt - r) ^ 2 + (τ / M) ^ 2 - r ^ 2 =
        β⁻¹ * (Pt + r - Pt - r) ^ 2 + (τ / M) ^ 2 - r ^ 2 ∧
      2 * (Pt + r - Pt - r) / 1 = 2 * (Pt + r - Pt - r) / β := by
  constructor <;> simp

/-- The tensile vertex `(0, Pt)` is on the surface. -/
theorem tensile_vertex (M r β Pt : ℝ) (hr : 0 < r) : F M r β Pt 0 Pt = 0 := by
  unfold F
  rw [ite_eq_left (by linarith)]
  ring

/-- The critical-state point `(M r, Pt + r)`, the crest of the surface, is on it. -/
theorem crest (M r β Pt : ℝ) (hM : M ≠ 0) : F M r β Pt (M * r) (Pt + r) = 0 := by
  unfold F
  rw [ite_eq_right (lt_irrefl _)]
  field_simp
  ring

/-- The compaction vertex `(0, Pt + r + r √β)` is on the surface. -/
theorem compaction_vertex (M r β Pt : ℝ) (hr : 0 < r) (hβ : 0 < β) :
    F M r β Pt 0 (Pt + r + r * Real.sqrt β) = 0 := by
  have hs := Real.sq_sqrt hβ.le
  have : 0 < r * Real.sqrt β := mul_pos hr (Real.sqrt_pos.2 hβ)
  unfold F
  rw [ite_eq_right (by linarith)]
  field_simp
  linear_combination r ^ 2 * hs

/-- Plastic dissipation `D = λ (τ ∂Q/∂τ + P ∂Q/∂P)` of the flow rule
`ε_pl = λ ∂Q/∂τ / 2`, `θ_pl = -λ ∂Q/∂P` (`θ` positive in dilation, `P` in
compression), with potential `Q = (P - Pt - r)² / b + (τ / N)² - r²`. -/
noncomputable def dissipation (N r β Pt l τ P : ℝ) : ℝ :=
  l * (τ * (2 * τ / N ^ 2) + P * (2 * (P - Pt - r) / (if P < Pt + r then 1 else β)))

/-- The dissipation is nonnegative at or outside the yield surface when the
potential is no flatter than the yield surface (`N² ≤ M²`, associated for
`N = M`) and the tensile strength satisfies `Pt ≤ 0 ≤ Pt + r`. -/
theorem dissipation_nonneg (M N r β Pt l τ P : ℝ) (hN : N ≠ 0)
    (hNM : N ^ 2 ≤ M ^ 2) (hβ : 0 < β) (hPt : Pt ≤ 0) (hr : 0 ≤ Pt + r) (hl : 0 ≤ l)
    (hF : 0 ≤ F M r β Pt τ P) : 0 ≤ dissipation N r β Pt l τ P := by
  unfold dissipation
  apply mul_nonneg hl
  have hτ : τ ^ 2 / M ^ 2 ≤ τ ^ 2 / N ^ 2 :=
    div_le_div_of_nonneg_left (sq_nonneg τ) (by positivity) hNM
  have e1 : τ * (2 * τ / N ^ 2) = 2 * (τ ^ 2 / N ^ 2) := by ring
  unfold F at hF
  have eM : (τ / M) ^ 2 = τ ^ 2 / M ^ 2 := by ring
  rw [eM] at hF
  have hτN : 0 ≤ τ ^ 2 / N ^ 2 := by positivity
  split_ifs at hF ⊢ with h
  · rw [e1, div_one]
    simp only [inv_one, one_mul] at hF
    rcases le_or_gt P 0 with hP | hP
    · nlinarith
    · nlinarith [mul_nonneg (sub_nonneg.2 hP.le) hr, mul_nonneg (neg_nonneg.2 hPt) (by linarith : (0:ℝ) ≤ Pt + 2 * r)]
  · push Not at h
    rw [e1]
    have : 0 ≤ P * (2 * (P - Pt - r) / β) :=
      mul_nonneg (by linarith) (div_nonneg (by linarith) hβ.le)
    linarith

end ModCamClay

/-! ### Golchin -/

namespace Golchin

/-- Shape term `A(p)` with the arctan argument `γ (pc + pt - 2p) / d`.
The Julia `Af` uses `d = 2 (pc - pt)`. -/
noncomputable def A (d pc pt γ p : ℝ) : ℝ :=
  (pc - pt) / (2 * Real.pi) * (2 * Real.arctan (γ * (pc + pt - 2 * p) / d) + Real.pi)

/-- Center `C` (Julia `Cf`). -/
noncomputable def C (pc pt γ : ℝ) : ℝ :=
  (pc - pt) / Real.pi * Real.arctan (γ / 2) + (pc + pt) / 2

/-- `F = B² (P - C + A)(P - C - A) + A² (τ - β P)²` for any `B`. -/
noncomputable def F (d pc pt γ β B τ P : ℝ) : ℝ :=
  B ^ 2 * (P - C pc pt γ + A d pc pt γ P) * (P - C pc pt γ - A d pc pt γ P) +
    A d pc pt γ P ^ 2 * (τ - β * P) ^ 2

/-- With `d = 2 (pc - pt)` the surface passes through both vertices
`(β Pt, Pt)` and `(β Pc, Pc)`. -/
theorem vertices (pc pt γ β B : ℝ) (h : pt < pc) :
    F (2 * (pc - pt)) pc pt γ β B (β * pt) pt = 0 ∧
      F (2 * (pc - pt)) pc pt γ β B (β * pc) pc = 0 := by
  have hd : pc - pt ≠ 0 := by linarith
  have hπ : Real.pi ≠ 0 := Real.pi_ne_zero
  have e1 : γ * (pc + pt - 2 * pt) / (2 * (pc - pt)) = γ / 2 := by field_simp; ring
  have e2 : γ * (pc + pt - 2 * pc) / (2 * (pc - pt)) = -(γ / 2) := by field_simp; ring
  unfold F A C
  rw [e1, e2, Real.arctan_neg]
  constructor
  · have : pt - ((pc - pt) / Real.pi * Real.arctan (γ / 2) + (pc + pt) / 2) +
        (pc - pt) / (2 * Real.pi) * (2 * Real.arctan (γ / 2) + Real.pi) = 0 := by
      field_simp; ring
    rw [this]; ring
  · have : pc - ((pc - pt) / Real.pi * Real.arctan (γ / 2) + (pc + pt) / 2) -
        (pc - pt) / (2 * Real.pi) * (2 * -Real.arctan (γ / 2) + Real.pi) = 0 := by
      field_simp; ring
    rw [this]; ring

/-- With the denominator `d = 2 pc`, `γ ≠ 0` and `B ≠ 0`, the tensile vertex
`(β Pt, Pt)` is on the surface only when `Pt = 0`. -/
theorem pc_denominator_tensile_vertex_iff (pc pt γ β B : ℝ) (h : pt < pc) (hc : 0 < pc)
    (hγ : γ ≠ 0) (hB : B ≠ 0) :
    F (2 * pc) pc pt γ β B (β * pt) pt = 0 ↔ pt = 0 := by
  have hπ := Real.pi_pos
  have hd : 0 < pc - pt := by linarith
  set x := γ * (pc + pt - 2 * pt) / (2 * pc)
  have ha := Real.neg_pi_div_two_lt_arctan x
  have hb := Real.neg_pi_div_two_lt_arctan (γ / 2)
  have hA : 0 < A (2 * pc) pc pt γ pt := by
    unfold A; apply mul_pos (by positivity); linarith
  have hCP : 0 < C pc pt γ - pt := by
    have : C pc pt γ - pt = (pc - pt) / (2 * Real.pi) * (2 * Real.arctan (γ / 2) + Real.pi) := by
      unfold C; field_simp; ring
    rw [this]; apply mul_pos (by positivity); linarith
  have hneg : pt - C pc pt γ - A (2 * pc) pc pt γ pt ≠ 0 := by linarith
  have key : A (2 * pc) pc pt γ pt = C pc pt γ - pt ↔ x = γ / 2 := by
    have : C pc pt γ - pt = (pc - pt) / (2 * Real.pi) * (2 * Real.arctan (γ / 2) + Real.pi) := by
      unfold C; field_simp; ring
    rw [this, A, mul_right_inj' (by positivity : (pc - pt) / (2 * Real.pi) ≠ 0)]
    constructor
    · intro h; exact Real.arctan_strictMono.injective (by linarith)
    · intro h; exact congrArg (fun y => 2 * Real.arctan y + Real.pi) h
  have hx : x = γ / 2 ↔ pt = 0 := by
    simp only [x]
    rw [div_eq_div_iff (by positivity) (by norm_num)]
    constructor
    · intro h; have := mul_left_cancel₀ hγ (by linarith : γ * (2 * (pc - pt)) = γ * (2 * pc)); linarith
    · intro h; rw [h]; ring
  unfold F; simp only [sub_self, mul_zero, zero_pow two_ne_zero, add_zero]
  rw [mul_eq_zero, mul_eq_zero, or_iff_left hneg, ← hx, ← key]
  simp only [pow_eq_zero_iff two_ne_zero, hB, false_or]
  constructor <;> intro h <;> linarith

end Golchin

/-! ### Rate-and-state friction (explicit state) -/

namespace RateState

/-- Julia: `compute_strain_rate(::RateStateFriction; τ, Ω_old, P)`, with
`σn = P (1 - λ)` the effective normal stress. -/
noncomputable def rate (V₀ μ₀ a b C D σn Ω τ : ℝ) : ℝ :=
  2 * V₀ * Real.sinh (max (τ - C) 0 / (a * σn)) * Real.exp (-(μ₀ + b * Ω) / a) / (2 * D)

/-- Julia: `compute_stress(::RateStateFriction; ε, Ω_old, P)`. -/
noncomputable def stress (V₀ μ₀ a b C D σn Ω ε : ℝ) : ℝ :=
  σn * (a * Real.arsinh (2 * D * ε / (2 * V₀) * Real.exp ((μ₀ + b * Ω) / a))) + C

theorem stress_rate (V₀ μ₀ a b C D σn Ω τ : ℝ) (hV : 0 < V₀) (ha : 0 < a) (hD : 0 < D)
    (hσ : 0 < σn) (hτ : C ≤ τ) :
    stress V₀ μ₀ a b C D σn Ω (rate V₀ μ₀ a b C D σn Ω τ) = τ := by
  unfold stress rate
  rw [max_eq_left (by linarith)]
  have he := (Real.exp_pos ((μ₀ + b * Ω) / a)).ne'
  have : 2 * D * (2 * V₀ * Real.sinh ((τ - C) / (a * σn)) * Real.exp (-(μ₀ + b * Ω) / a) / (2 * D)) /
      (2 * V₀) * Real.exp ((μ₀ + b * Ω) / a) = Real.sinh ((τ - C) / (a * σn)) := by
    rw [neg_div, Real.exp_neg]
    field_simp
  rw [this, Real.arsinh_sinh]
  field_simp
  ring

theorem rate_stress (V₀ μ₀ a b C D σn Ω ε : ℝ) (hV : 0 < V₀) (ha : 0 < a) (hD : 0 < D)
    (hσ : 0 < σn) (hε : 0 ≤ ε) :
    rate V₀ μ₀ a b C D σn Ω (stress V₀ μ₀ a b C D σn Ω ε) = ε := by
  have hx : 0 ≤ 2 * D * ε / (2 * V₀) * Real.exp ((μ₀ + b * Ω) / a) := by positivity
  unfold rate stress
  rw [max_eq_left (by
    have := Real.arsinh_nonneg_iff.2 hx
    simp only [add_sub_cancel_right]
    positivity)]
  have hdiv : σn * (a * Real.arsinh (2 * D * ε / (2 * V₀) * Real.exp ((μ₀ + b * Ω) / a))) + C - C =
      a * σn * Real.arsinh (2 * D * ε / (2 * V₀) * Real.exp ((μ₀ + b * Ω) / a)) := by ring
  rw [hdiv, mul_div_cancel_left₀ _ (by positivity), Real.sinh_arsinh]
  have he := (Real.exp_pos ((μ₀ + b * Ω) / a)).ne'
  rw [neg_div, Real.exp_neg]
  field_simp

/-- Above the cohesion the strain rate increases strictly with the stress. -/
theorem rate_strictMonoOn (V₀ μ₀ a b C D σn Ω : ℝ) (hV : 0 < V₀) (ha : 0 < a) (hD : 0 < D)
    (hσ : 0 < σn) : StrictMonoOn (rate V₀ μ₀ a b C D σn Ω) (Set.Ici C) := by
  intro x hx y hy hxy
  simp only [Set.mem_Ici] at hx hy
  unfold rate
  rw [max_eq_left (by linarith), max_eq_left (by linarith)]
  have h : Real.sinh ((x - C) / (a * σn)) < Real.sinh ((y - C) / (a * σn)) :=
    Real.sinh_lt_sinh.2 (div_lt_div_of_pos_right (by linarith) (by positivity))
  have he := Real.exp_pos (-(μ₀ + b * Ω) / a)
  apply div_lt_div_of_pos_right _ (by positivity)
  exact mul_lt_mul_of_pos_right (mul_lt_mul_of_pos_left h (by positivity)) he

/-- Julia `update_Ω` (large-step branch), as `Θ = exp Ω`: the state after
time `t` at constant slip rate `V`. -/
noncomputable def theta (V₀ L V Θ₀ t : ℝ) : ℝ :=
  V₀ / V + (Θ₀ - V₀ / V) * Real.exp (-(V * t) / L)

/-- `theta` solves the aging law `dΘ/dt = V₀/L - V Θ / L` with `Θ(0) = Θ₀`
exactly, for any time step. -/
theorem theta_aging (V₀ L V Θ₀ t : ℝ) (hV : V ≠ 0) (hL : L ≠ 0) :
    theta V₀ L V Θ₀ 0 = Θ₀ ∧
      HasDerivAt (theta V₀ L V Θ₀) (V₀ / L - V * theta V₀ L V Θ₀ t / L) t := by
  refine ⟨by simp [theta], ?_⟩
  have h : HasDerivAt (fun t => -(V * t) / L) (-V / L) t := by
    simpa using ((hasDerivAt_id t).const_mul V).neg.div_const L
  have := (h.exp.const_mul (Θ₀ - V₀ / V)).const_add (V₀ / V)
  have e : theta V₀ L V Θ₀ t = V₀ / V + (Θ₀ - V₀ / V) * Real.exp (-(V * t) / L) := rfl
  convert this using 1
  · rfl
  · rw [e]; field_simp; ring

/-- The small-step branch `Θ₀ (1 - x) + V₀ dt / L`, `x = V dt / L`, is the
first-order expansion of `theta` in `x`: they differ by
`(Θ₀ - V₀/V) (exp (-x) - 1 + x)`. -/
theorem theta_small_step (V₀ L V Θ₀ t : ℝ) (hV : V ≠ 0) (hL : L ≠ 0) :
    theta V₀ L V Θ₀ t - (Θ₀ * (1 - V * t / L) + V₀ * t / L) =
      (Θ₀ - V₀ / V) * (Real.exp (-(V * t / L)) - 1 + V * t / L) := by
  unfold theta
  rw [neg_div]
  field_simp
  ring

end RateState

end Rheology
