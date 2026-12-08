module

public import Mathlib.Tactic

@[expose] public section

namespace Rheology

/-- A network of elements whose strain rate is affine in their stress,
`ε = a • τ + b`, with a scalar compliance `a` and an offset `b` in the space `V`
of stresses (scalars, or tensors in Voigt components). A dashpot has
`a = 1/(2η)`, `b = 0`; a backward-Euler spring has `a = 1/(2GΔt)`,
`b = -τ₀/(2GΔt)`. -/
inductive Net (K V : Type) where
  | leaf (a : K) (b : V)
  | series (l r : Net K V)
  | parallel (l r : Net K V)

namespace Net

variable {K V : Type}

section Defs

variable [Field K] [AddCommGroup V] [Module K V]

def dashpot (η : K) : Net K V := leaf (1 / (2 * η)) 0

def spring (G dt : K) (τ₀ : V) : Net K V := leaf (1 / (2 * G * dt)) (-(1 / (2 * G * dt)) • τ₀)

/-- Network constraints: series members share the stress and add strain rates;
parallel members share the strain rate and add stresses. The existentials are
the local unknowns of the generated equation system. -/
def Holds : Net K V → V → V → Prop
  | leaf a b, τ, ε => ε = a • τ + b
  | series l r, τ, ε => ∃ ε₁ ε₂, l.Holds τ ε₁ ∧ r.Holds τ ε₂ ∧ ε = ε₁ + ε₂
  | parallel l r, τ, ε => ∃ τ₁ τ₂, l.Holds τ₁ ε ∧ r.Holds τ₂ ε ∧ τ = τ₁ + τ₂

/-- Effective compliance: compliances add in series, stiffnesses in parallel. -/
def compliance : Net K V → K
  | leaf a _ => a
  | series l r => l.compliance + r.compliance
  | parallel l r => (l.compliance⁻¹ + r.compliance⁻¹)⁻¹

/-- Effective strain-rate offset (minus the history term of the springs). -/
def offset : Net K V → V
  | leaf _ b => b
  | series l r => l.offset + r.offset
  | parallel l r =>
      (l.compliance⁻¹ + r.compliance⁻¹)⁻¹ •
        (l.compliance⁻¹ • l.offset + r.compliance⁻¹ • r.offset)

/-- Network stress for a prescribed strain rate. -/
def stress (n : Net K V) (ε : V) : V := n.compliance⁻¹ • (ε - n.offset)

/-- Element states `(a, b, τ, ε)` in depth-first leaf order, given the network
stress and strain rate (the witnesses of `Holds`, see `holds_iff`). -/
def leafStates : Net K V → V → V → List (K × V × V × V)
  | leaf a b, τ, ε => [(a, b, τ, ε)]
  | series l r, τ, _ =>
      l.leafStates τ (l.compliance • τ + l.offset) ++
        r.leafStates τ (r.compliance • τ + r.offset)
  | parallel l r, _, ε => l.leafStates (l.stress ε) ε ++ r.leafStates (r.stress ε) ε

/-- Element stresses in depth-first leaf order. -/
def leafStresses (n : Net K V) (τ ε : V) : List V :=
  (n.leafStates τ ε).map fun s => s.2.2.1

end Defs

/-- Every element has a positive compliance (positive viscosity, modulus, time step). -/
def Positive : Net ℝ V → Prop
  | leaf a _ => 0 < a
  | series l r => l.Positive ∧ r.Positive
  | parallel l r => l.Positive ∧ r.Positive

variable [AddCommGroup V] [Module ℝ V]

omit [AddCommGroup V] [Module ℝ V] in
theorem compliance_pos (n : Net ℝ V) (h : n.Positive) : 0 < n.compliance := by
  induction n with
  | leaf a b => exact h
  | series l r ihl ihr =>
      exact add_pos (ihl h.1) (ihr h.2)
  | parallel l r ihl ihr =>
      have := ihl h.1
      have := ihr h.2
      simp only [compliance]
      positivity

/-- Any well-formed network is equivalent to a single affine element. -/
theorem holds_iff (n : Net ℝ V) (h : n.Positive) (τ ε : V) :
    n.Holds τ ε ↔ ε = n.compliance • τ + n.offset := by
  induction n generalizing τ ε with
  | leaf a b => exact Iff.rfl
  | series l r ihl ihr =>
      simp only [Holds, compliance, offset]
      constructor
      · rintro ⟨ε₁, ε₂, h₁, h₂, rfl⟩
        rw [ihl h.1] at h₁
        rw [ihr h.2] at h₂
        rw [h₁, h₂]
        module
      · intro hε
        refine ⟨_, _, (ihl h.1 τ _).2 rfl, (ihr h.2 τ _).2 rfl, ?_⟩
        rw [hε]
        module
  | parallel l r ihl ihr =>
      have hl := ne_of_gt (compliance_pos l h.1)
      have hr := ne_of_gt (compliance_pos r h.2)
      have hS : l.compliance⁻¹ + r.compliance⁻¹ ≠ 0 := by
        have := compliance_pos l h.1
        have := compliance_pos r h.2
        positivity
      simp only [Holds, compliance, offset]
      constructor
      · rintro ⟨τ₁, τ₂, h₁, h₂, rfl⟩
        rw [ihl h.1] at h₁
        rw [ihr h.2] at h₂
        have e₁ : τ₁ = l.compliance⁻¹ • (ε - l.offset) := by
          rw [h₁, add_sub_cancel_right, smul_smul, inv_mul_cancel₀ hl, one_smul]
        have e₂ : τ₂ = r.compliance⁻¹ • (ε - r.offset) := by
          rw [h₂, add_sub_cancel_right, smul_smul, inv_mul_cancel₀ hr, one_smul]
        rw [e₁, e₂]
        calc ε = ((l.compliance⁻¹ + r.compliance⁻¹)⁻¹ *
              (l.compliance⁻¹ + r.compliance⁻¹)) • ε := by rw [inv_mul_cancel₀ hS, one_smul]
          _ = _ := by module
      · intro hε
        refine ⟨l.compliance⁻¹ • (ε - l.offset), r.compliance⁻¹ • (ε - r.offset),
          (ihl h.1 _ _).2 ?_, (ihr h.2 _ _).2 ?_, ?_⟩
        · rw [smul_smul, mul_inv_cancel₀ hl, one_smul, sub_add_cancel]
        · rw [smul_smul, mul_inv_cancel₀ hr, one_smul, sub_add_cancel]
        · have hk : (l.compliance⁻¹ + r.compliance⁻¹) * (l.compliance⁻¹ + r.compliance⁻¹)⁻¹ = 1 :=
            mul_inv_cancel₀ hS
          rw [hε]
          linear_combination (norm := module)
            hk • (-(τ + (l.compliance⁻¹ • l.offset + r.compliance⁻¹ • r.offset)))

/-- The stress for a prescribed strain rate exists and is unique. -/
theorem holds_stress_iff (n : Net ℝ V) (h : n.Positive) (τ ε : V) :
    n.Holds τ ε ↔ τ = n.stress ε := by
  have hA := ne_of_gt (compliance_pos n h)
  rw [holds_iff n h, stress]
  constructor
  · intro hε
    rw [hε, add_sub_cancel_right, smul_smul, inv_mul_cancel₀ hA, one_smul]
  · intro hτ
    rw [hτ, smul_smul, mul_inv_cancel₀ hA, one_smul, sub_add_cancel]

/-- Each element state satisfies its own law `ε = a • τ + b`. -/
theorem leafStates_valid (n : Net ℝ V) (h : n.Positive) (τ ε : V) (hn : n.Holds τ ε) :
    ∀ s ∈ n.leafStates τ ε, s.2.2.2 = s.1 • s.2.2.1 + s.2.1 := by
  induction n generalizing τ ε with
  | leaf a b =>
      intro s hs
      simp only [leafStates, List.mem_singleton] at hs
      subst hs
      exact hn
  | series l r ihl ihr =>
      intro s hs
      simp only [leafStates, List.mem_append] at hs
      rcases hs with hs | hs
      · exact ihl h.1 _ _ ((holds_iff l h.1 _ _).2 rfl) s hs
      · exact ihr h.2 _ _ ((holds_iff r h.2 _ _).2 rfl) s hs
  | parallel l r ihl ihr =>
      intro s hs
      simp only [leafStates, List.mem_append] at hs
      rcases hs with hs | hs
      · exact ihl h.1 _ _ ((holds_stress_iff l h.1 _ _).2 rfl) s hs
      · exact ihr h.2 _ _ ((holds_stress_iff r h.2 _ _).2 rfl) s hs

end Net

end Rheology
