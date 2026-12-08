module

public import Rheology.Network
public import Rheology.Tensor

@[expose] public section

namespace Rheology

namespace Net

variable {K V : Type}

section Defs

variable [Field K] [AddCommGroup V] [Module K V]

/-- The history tensor `H`: the solve is posed on the assembled strain rate
`ε + H` (Julia: `effective_strain_rate_correction`). -/
def history (n : Net K V) : V := -n.offset

/-- Effective viscosity `1/(2A)`: a dashpot gives `η`, a spring `GΔt`. -/
def viscosity (n : Net K V) : K := (2 * n.compliance)⁻¹

/-- Members joined in series, in order. -/
def seriesOf : Net K V → List (Net K V) → Net K V
  | m, [] => m
  | m, k :: ks => series m (seriesOf k ks)

/-- Members joined in parallel, in order. -/
def parallelOf : Net K V → List (Net K V) → Net K V
  | m, [] => m
  | m, k :: ks => parallel m (parallelOf k ks)

/-- The same network with every element offset removed (no elastic history). -/
def historyFree : Net K V → Net K V
  | leaf a _ => leaf a 0
  | series l r => series l.historyFree r.historyFree
  | parallel l r => parallel l.historyFree r.historyFree

end Defs

section Proofs

variable [AddCommGroup V] [Module ℝ V]

omit [Module ℝ V] in
theorem compliance_historyFree (n : Net ℝ V) : n.historyFree.compliance = n.compliance := by
  induction n with
  | leaf a b => rfl
  | series l r ihl ihr => simp only [historyFree, compliance, ihl, ihr]
  | parallel l r ihl ihr => simp only [historyFree, compliance, ihl, ihr]

theorem offset_historyFree (n : Net ℝ V) : n.historyFree.offset = 0 := by
  induction n with
  | leaf a b => rfl
  | series l r ihl ihr => simp only [historyFree, offset, ihl, ihr, add_zero]
  | parallel l r ihl ihr => simp only [historyFree, offset, ihl, ihr, smul_zero, add_zero]

omit [Module ℝ V] in
theorem positive_historyFree (n : Net ℝ V) (h : n.Positive) : n.historyFree.Positive := by
  induction n with
  | leaf a b => exact h
  | series l r ihl ihr => exact ⟨ihl h.1, ihr h.2⟩
  | parallel l r ihl ihr => exact ⟨ihl h.1, ihr h.2⟩

theorem history_spring (G dt : ℝ) (τ₀ : V) :
    (spring G dt τ₀ : Net ℝ V).history = (1 / (2 * G * dt)) • τ₀ := by
  simp only [history, spring, offset, neg_smul, neg_neg]

theorem history_dashpot (η : ℝ) : (dashpot η : Net ℝ V).history = 0 := by
  simp only [history, dashpot, offset, neg_zero]

omit [Module ℝ V] in
theorem viscosity_dashpot (η : ℝ) : (dashpot η : Net ℝ V).viscosity = η := by
  simp only [viscosity, dashpot, compliance]
  field_simp

theorem viscosity_spring (G dt : ℝ) : (spring G dt 0 : Net ℝ V).viscosity = G * dt := by
  simp only [viscosity, spring, compliance]
  field_simp

/-- Histories add in series. -/
theorem history_seriesOf (m : Net ℝ V) (ms : List (Net ℝ V)) :
    (seriesOf m ms).history = m.history + (ms.map history).sum := by
  induction ms generalizing m with
  | nil => simp [seriesOf]
  | cons k ks ih =>
      simp only [seriesOf, List.map_cons, List.sum_cons, ← ih]
      simp only [history, offset, neg_add]

omit [AddCommGroup V] [Module ℝ V] in
/-- Viscosities add in parallel. -/
theorem viscosity_parallel (l r : Net ℝ V) :
    (parallel l r).viscosity = l.viscosity + r.viscosity := by
  simp only [viscosity, compliance, mul_inv, inv_inv]
  ring

/-- The viscosity-weighted history `η • H` adds in parallel. -/
theorem moment_parallel (l r : Net ℝ V) (hl : l.Positive) (hr : r.Positive) :
    (parallel l r).viscosity • (parallel l r).history =
      l.viscosity • l.history + r.viscosity • r.history := by
  have := compliance_pos l hl
  have := compliance_pos r hr
  have hS : l.compliance⁻¹ + r.compliance⁻¹ ≠ 0 := by positivity
  have hk := mul_inv_cancel₀ hS
  simp only [viscosity, history, compliance, offset, mul_inv, inv_inv]
  linear_combination (norm := module)
    hk • (-(2 : ℝ)⁻¹ • (l.compliance⁻¹ • l.offset + r.compliance⁻¹ • r.offset))

omit [AddCommGroup V] [Module ℝ V] in
theorem positive_parallelOf (m : Net ℝ V) (ms : List (Net ℝ V))
    (hm : m.Positive) (hms : ∀ k ∈ ms, k.Positive) : (parallelOf m ms).Positive := by
  induction ms generalizing m with
  | nil => exact hm
  | cons k ks ih =>
      exact ⟨hm, ih k (hms k (by simp)) fun j hj => hms j (by simp [hj])⟩

omit [AddCommGroup V] [Module ℝ V] in
theorem viscosity_parallelOf (m : Net ℝ V) (ms : List (Net ℝ V)) :
    (parallelOf m ms).viscosity = m.viscosity + (ms.map viscosity).sum := by
  induction ms generalizing m with
  | nil => simp [parallelOf]
  | cons k ks ih => simp only [parallelOf, viscosity_parallel, ih, List.map_cons, List.sum_cons]

theorem moment_parallelOf (m : Net ℝ V) (ms : List (Net ℝ V))
    (hm : m.Positive) (hms : ∀ k ∈ ms, k.Positive) :
    (parallelOf m ms).viscosity • (parallelOf m ms).history =
      m.viscosity • m.history + (ms.map fun k => k.viscosity • k.history).sum := by
  induction ms generalizing m with
  | nil => simp [parallelOf]
  | cons k ks ih =>
      have hk := hms k (by simp)
      have hks : ∀ j ∈ ks, j.Positive := fun j hj => hms j (by simp [hj])
      simp only [parallelOf, moment_parallel m _ hm (positive_parallelOf k ks hk hks),
        ih k hk hks, List.map_cons, List.sum_cons]

omit [AddCommGroup V] [Module ℝ V] in
theorem viscosity_pos (n : Net ℝ V) (h : n.Positive) : 0 < n.viscosity := by
  have := compliance_pos n h
  simp only [viscosity]
  positivity

/-- The history of a parallel block is its viscosity-weighted member history
over the block viscosity `η_KV`, the sum of the member viscosities. -/
theorem history_parallelOf (m : Net ℝ V) (ms : List (Net ℝ V))
    (hm : m.Positive) (hms : ∀ k ∈ ms, k.Positive) :
    (parallelOf m ms).history =
      (m.viscosity + (ms.map viscosity).sum)⁻¹ •
        (m.viscosity • m.history + (ms.map fun k => k.viscosity • k.history).sum) := by
  have hpos := viscosity_pos _ (positive_parallelOf m ms hm hms)
  rw [← moment_parallelOf m ms hm hms, ← viscosity_parallelOf, smul_smul,
    inv_mul_cancel₀ hpos.ne', one_smul]

/-- A spring of a member with viscosity `η_M` contributes `η* τ₀ / 2` to the
member's viscosity-weighted history, with `η* = η_M / (GΔt)`. A direct spring
has `η_M = GΔt`, so `η* = 1`. -/
theorem moment_spring (η G dt : ℝ) (τ₀ : V) :
    η • (spring G dt τ₀ : Net ℝ V).history = (2 : ℝ)⁻¹ • (η / (G * dt)) • τ₀ := by
  rw [history_spring, smul_smul, smul_smul]
  congr 1
  ring

/-- Elastic history only shifts the strain rate: the stress is the
history-free response to the assembled strain rate `E = ε + H`. -/
theorem holds_iff_historyFree (n : Net ℝ V) (h : n.Positive) (τ ε : V) :
    n.Holds τ ε ↔ n.historyFree.Holds τ (ε + n.history) := by
  rw [holds_iff n h, holds_iff _ (positive_historyFree n h), compliance_historyFree,
    offset_historyFree, history, add_zero]
  constructor
  · intro hε
    rw [hε]
    abel
  · intro hε
    rw [← hε]
    abel

/-- The stress is coaxial with `E = ε + H`: `τ = E / A`. -/
theorem stress_coaxial (n : Net ℝ V) (h : n.Positive) (τ ε : V) (hn : n.Holds τ ε) :
    τ = n.compliance⁻¹ • (ε + n.history) := by
  rw [holds_stress_iff n h] at hn
  rw [hn, stress, history, sub_eq_add_neg]

/-- The reduction used by the solver. For any invariant `N` homogeneous of
degree one (such as the second invariant), the stress invariant is the stress
of the history-free scalar problem at `E_II = N E`, and the stress tensor is
`τ_II n` with `n = E / E_II`. -/
theorem reduction (n : Net ℝ V) (h : n.Positive) (N : V → ℝ)
    (hN : ∀ (s : ℝ) (v : V), N (s • v) = |s| * N v) (τ ε : V) (hn : n.Holds τ ε) :
    N τ = n.compliance⁻¹ * N (ε + n.history) ∧
      (N (ε + n.history) ≠ 0 →
        τ = N τ • (N (ε + n.history))⁻¹ • (ε + n.history)) := by
  have hA := compliance_pos n h
  have hτ := stress_coaxial n h τ ε hn
  have hNτ : N τ = n.compliance⁻¹ * N (ε + n.history) := by
    rw [hτ, hN, abs_of_pos (inv_pos.2 hA)]
  refine ⟨hNτ, fun hE => ?_⟩
  rw [smul_smul, hNτ, mul_assoc, mul_inv_cancel₀ hE, mul_one]
  exact hτ

/-- The scalar history-free network at `E_II` gives `τ_II`. -/
theorem stress_historyFree_scalar (n : Net ℝ ℝ) (EII : ℝ) :
    n.historyFree.stress EII = n.compliance⁻¹ * EII := by
  rw [stress, compliance_historyFree, offset_historyFree, sub_zero, smul_eq_mul]

end Proofs

end Net

/-- The 3D second invariant is homogeneous of degree one. -/
theorem invariant3D_homogeneous (s : ℝ) (a : Voigt3 ℝ) :
    invariant3D (s • a) = |s| * invariant3D a :=
  invariant3D_scale s a

/-- The 2D second invariant is homogeneous of degree one. -/
theorem invariant2D_homogeneous (s : ℝ) (a : Voigt2 ℝ) :
    invariant2D (s • a) = |s| * invariant2D a :=
  invariant2D_scale s a

end Rheology
