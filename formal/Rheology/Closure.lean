module

public import Rheology.History

@[expose] public section

/-!
Shifted unknowns and closure unknowns of history-bearing blocks.

Inside a parallel block `b` the solver works with the history-free (shifted)
block strain rate `x̃_b = A_b τ` and member stresses `x̃_j = A_j⁻¹ x̃_b`, all
coaxial with `τ`. The physical tensors differ from them by history terms only.
A state-dependent element is linearized by its secant viscosity, evaluated at a
closure unknown (`e_b` for a direct element, `t_j` for an element of a
sub-branch) whose residual compares it with the invariant of the physical
tensor. When those residuals vanish, every element obeys its nonlinear tensor
law.
-/

namespace Rheology

namespace Net

variable {V : Type} [AddCommGroup V] [Module ℝ V]

/-- The physical strain rate of a block is the shifted rate `x̃_b = A_b τ` minus
the block history `H_b = Σ η*ᵢ τ⁰ᵢ / (2 η_KV,b)` (see `history_parallelOf`). -/
theorem rate_shift (b : Net ℝ V) (h : b.Positive) (τ ε : V) (hb : b.Holds τ ε) :
    ε = b.compliance • τ - b.history := by
  rw [holds_iff b h] at hb
  rw [hb, history, sub_neg_eq_add]

/-- The shifted rate solves the history-free block problem at the same stress. -/
theorem shifted_holds (b : Net ℝ V) (h : b.Positive) (τ : V) :
    b.historyFree.Holds τ (b.compliance • τ) := by
  rw [holds_iff _ (positive_historyFree b h), compliance_historyFree, offset_historyFree, add_zero]

/-- The physical stress of a block member `l` with `2 η_M = A_l⁻¹`:
`τ_l = 2 η_M x̃_b - 2 η_M H_b + 2 η_M H_l`, where `2 η_M H_b` is
`(η_M / η_KV) Σ_{i∈b} η*ᵢ τ⁰ᵢ` and `2 η_M H_l` is `Σ_{k∈l} η*_k τ⁰_k`. -/
theorem member_stress_shift (b l : Net ℝ V) (hb : b.Positive) (hl : l.Positive)
    (τ ε τₗ : V) (hbε : b.Holds τ ε) (hlε : l.Holds τₗ ε) :
    τₗ = l.compliance⁻¹ • (b.compliance • τ) - l.compliance⁻¹ • b.history +
      l.compliance⁻¹ • l.history := by
  rw [holds_stress_iff l hl, stress, rate_shift b hb τ ε hbε] at hlε
  rw [hlε]
  simp only [history]
  module

/-- A member's physical stress equals its shifted stress `2 η_M x̃_b` exactly
when the member history equals the block history. A yield condition evaluated
on the shifted stress is therefore wrong in a block whose members carry
different histories, such as a direct dashpot beside a loaded spring. -/
theorem member_shift_eq_iff (b l : Net ℝ V) (hb : b.Positive) (hl : l.Positive)
    (τ ε τₗ : V) (hbε : b.Holds τ ε) (hlε : l.Holds τₗ ε) :
    τₗ = l.compliance⁻¹ • (b.compliance • τ) ↔ l.history = b.history := by
  have hc : l.compliance⁻¹ ≠ 0 := inv_ne_zero (compliance_pos l hl).ne'
  rw [member_stress_shift b l hb hl τ ε τₗ hbε hlε]
  constructor
  · intro h
    have h' : l.compliance⁻¹ • (l.history - b.history) = 0 := by
      rw [smul_sub]
      linear_combination (norm := module) h
    rcases smul_eq_zero.1 h' with h0 | h0
    · exact absurd h0 hc
    · exact sub_eq_zero.1 h0
  · intro h
    rw [h]
    abel

/-- A direct element with stress law `σ` (Julia: `compute_stress(r; ε = e)`)
linearized by its secant viscosity `σ e / (2 e)` at the closure unknown `e`.
If `e` is the invariant `N ε` of the physical strain rate, the element stress
is `σ(ε_II) ε / ε_II`. -/
theorem direct_secant (σ : ℝ → ℝ) (N : V → ℝ) (e : ℝ) (τ ε : V)
    (hpos : 0 < σ e / (2 * e)) (hd : (dashpot (σ e / (2 * e)) : Net ℝ V).Holds τ ε)
    (he : e = N ε) : τ = (σ (N ε) / N ε) • ε := by
  have he0 : e ≠ 0 := by
    rintro rfl
    simp at hpos
  have hσ : σ e ≠ 0 := by
    rintro h0
    simp [h0] at hpos
  simp only [dashpot, Holds, add_zero] at hd
  rw [← he, hd, smul_smul]
  field_simp
  simp

/-- An element of a sub-branch with strain-rate law `g` (Julia:
`compute_strain_rate(r; τ = t)`) linearized by its secant viscosity
`t / (2 g t)` at the closure unknown `t`. If `t` is the invariant `N τ` of the
physical stress, the element strain rate is `g(τ_II) τ / τ_II`. -/
theorem branch_secant (g : ℝ → ℝ) (N : V → ℝ) (t : ℝ) (τ ε : V)
    (hpos : 0 < t / (2 * g t)) (hd : (dashpot (t / (2 * g t)) : Net ℝ V).Holds τ ε)
    (ht : t = N τ) : ε = (g (N τ) / N τ) • τ := by
  have ht0 : t ≠ 0 := by
    rintro rfl
    simp at hpos
  have hg : g t ≠ 0 := by
    rintro h0
    simp [h0] at hpos
  simp only [dashpot, Holds, add_zero] at hd
  rw [← ht, hd]
  congr 1
  field_simp

/-- Closure for a direct state-dependent element `d` of a block `parallel d r`:
when the residual `e - N(x̃_b - H_b)` vanishes, the element stress obeys its
nonlinear tensor law at the physical block strain rate. -/
theorem block_direct_closure (σ : ℝ → ℝ) (N : V → ℝ) (e : ℝ) (r : Net ℝ V)
    (hb : (parallel (dashpot (σ e / (2 * e))) r : Net ℝ V).Positive) (τ ε : V)
    (hbε : (parallel (dashpot (σ e / (2 * e))) r : Net ℝ V).Holds τ ε)
    (hclose : e = N ((parallel (dashpot (σ e / (2 * e))) r : Net ℝ V).compliance • τ -
      (parallel (dashpot (σ e / (2 * e))) r : Net ℝ V).history)) :
    ∃ τ₁ τ₂, τ₁ = (σ (N ε) / N ε) • ε ∧ r.Holds τ₂ ε ∧ τ = τ₁ + τ₂ := by
  have hε := rate_shift _ hb τ ε hbε
  obtain ⟨τ₁, τ₂, h₁, h₂, rfl⟩ := hbε
  have hpos : 0 < σ e / (2 * e) := by
    have := hb.1
    simp only [dashpot, Positive] at this
    have hη : σ e / (2 * e) ≠ 0 := by
      rintro h0
      simp [h0] at this
    rcases lt_or_gt_of_ne hη with hn | hp
    · have : 1 / (2 * (σ e / (2 * e))) < 0 := by
        apply div_neg_of_pos_of_neg one_pos
        linarith
      linarith
    · exact hp
  exact ⟨τ₁, τ₂, direct_secant σ N e τ₁ ε hpos h₁ (by rw [hclose, ← hε]), h₂, rfl⟩

/-- Closure for a state-dependent element `d` at the head of a sub-branch
`series d s` of a block: when the residual
`t - N(2 η_M x̃_b - 2 η_M H_b + 2 η_M H_j)` vanishes, the element strain rate
obeys its nonlinear tensor law at the physical sub-branch stress. -/
theorem block_branch_closure (g : ℝ → ℝ) (N : V → ℝ) (t : ℝ) (s r : Net ℝ V)
    (hb : (parallel (series (dashpot (t / (2 * g t))) s) r : Net ℝ V).Positive) (τ ε : V)
    (hbε : (parallel (series (dashpot (t / (2 * g t))) s) r : Net ℝ V).Holds τ ε)
    (hclose : t = N (
      (series (dashpot (t / (2 * g t))) s : Net ℝ V).compliance⁻¹ •
          ((parallel (series (dashpot (t / (2 * g t))) s) r : Net ℝ V).compliance • τ) -
        (series (dashpot (t / (2 * g t))) s : Net ℝ V).compliance⁻¹ •
          (parallel (series (dashpot (t / (2 * g t))) s) r : Net ℝ V).history +
        (series (dashpot (t / (2 * g t))) s : Net ℝ V).compliance⁻¹ •
          (series (dashpot (t / (2 * g t))) s : Net ℝ V).history)) :
    ∃ τ₁ τ₂ ε₁ ε₂, ε₁ = (g (N τ₁) / N τ₁) • τ₁ ∧ s.Holds τ₁ ε₂ ∧ r.Holds τ₂ ε ∧
      τ = τ₁ + τ₂ ∧ ε = ε₁ + ε₂ := by
  have hshift := fun τₗ hl => member_stress_shift _ _ hb hb.1 τ ε τₗ hbε hl
  obtain ⟨τ₁, τ₂, h₁, h₂, rfl⟩ := hbε
  have hτ₁ := hshift τ₁ h₁
  obtain ⟨ε₁, ε₂, hd, hs, rfl⟩ := h₁
  have hpos : 0 < t / (2 * g t) := by
    have := hb.1.1
    simp only [dashpot, Positive] at this
    have hη : t / (2 * g t) ≠ 0 := by
      rintro h0
      simp [h0] at this
    rcases lt_or_gt_of_ne hη with hn | hp
    · have : 1 / (2 * (t / (2 * g t))) < 0 := by
        apply div_neg_of_pos_of_neg one_pos
        linarith
      linarith
    · exact hp
  exact ⟨τ₁, τ₂, ε₁, ε₂, branch_secant g N t τ₁ ε₁ hpos hd (by rw [hclose, ← hτ₁]), hs, h₂,
    rfl, rfl⟩

end Net

end Rheology
