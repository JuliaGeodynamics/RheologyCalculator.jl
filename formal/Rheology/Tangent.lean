module

public import Rheology.Encoding
public import Mathlib.Analysis.Calculus.FDeriv.Prod
public import Mathlib.Analysis.Calculus.FDeriv.Add
public import Mathlib.Analysis.Calculus.FDeriv.Comp
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Add

@[expose] public section

/-!
Consistent tangents and the Newton step.

`tangent` differentiates the converged local solve through the implicit
function theorem: the residual vanishes along the solution curve `ε ↦ x ε`, so
`R_x x' + R_ε = 0`. For linear elements the tangent is the effective stiffness
`1/A`, the same along every direction of a tensor strain rate. Newton's method
reaches the root of an affine residual in one step.
-/

namespace Rheology

section Implicit

variable {E F G : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedAddCommGroup F]
  [NormedSpace ℝ F] [NormedAddCommGroup G] [NormedSpace ℝ G]

/-- Differentiating `R (x ε) ε = 0` gives `R_x x' + R_ε = 0`. -/
theorem implicit_tangent (R : F → E → G) (x : E → F) (ε₀ : E) (Rx : F →L[ℝ] G) (Rε : E →L[ℝ] G)
    (x' : E →L[ℝ] F) (hR : HasFDerivAt (fun p : F × E => R p.1 p.2) (Rx.coprod Rε) (x ε₀, ε₀))
    (hx : HasFDerivAt x x' ε₀) (h0 : ∀ ε, R (x ε) ε = 0) :
    Rx.comp x' + Rε = 0 := by
  have h1 : HasFDerivAt (fun ε => R (x ε) ε) ((Rx.coprod Rε).comp (x'.prod (ContinuousLinearMap.id ℝ E))) ε₀ :=
    HasFDerivAt.comp (f := fun ε => (x ε, ε)) ε₀ hR (hx.prodMk (hasFDerivAt_id ε₀))
  have h2 : HasFDerivAt (fun ε => R (x ε) ε) (0 : E →L[ℝ] G) ε₀ := by
    have : (fun ε => R (x ε) ε) = fun _ => (0 : G) := funext h0
    rw [this]
    exact hasFDerivAt_const 0 ε₀
  have h3 := h1.unique h2
  ext v
  simpa using congrArg (fun L : E →L[ℝ] G => L v) h3

/-- With an invertible residual Jacobian `J = R_x`, `x' = -J⁻¹ R_ε`: the
formula `tangent` evaluates. -/
theorem implicit_tangent_solve (R : F → E → G) (x : E → F) (ε₀ : E) (J : F ≃L[ℝ] G)
    (Rε : E →L[ℝ] G) (x' : E →L[ℝ] F)
    (hR : HasFDerivAt (fun p : F × E => R p.1 p.2) ((J : F →L[ℝ] G).coprod Rε) (x ε₀, ε₀))
    (hx : HasFDerivAt x x' ε₀) (h0 : ∀ ε, R (x ε) ε = 0) :
    x' = -((J.symm : G →L[ℝ] F).comp Rε) := by
  have h := implicit_tangent R x ε₀ J Rε x' hR hx h0
  have h' : (J.symm : G →L[ℝ] F).comp ((J : F →L[ℝ] G).comp x' + Rε) = 0 := by
    rw [h, ContinuousLinearMap.comp_zero]
  rw [ContinuousLinearMap.comp_add, ← ContinuousLinearMap.comp_assoc,
    ContinuousLinearEquiv.coe_symm_comp_coe, ContinuousLinearMap.id_comp] at h'
  exact eq_neg_of_add_eq_zero_left h'

/-- One Newton step `x₁ = x₀ - J⁻¹ R(x₀)` solves an affine residual
`R x = J x + c` exactly, from any starting point. -/
theorem newton_affine (J : F ≃L[ℝ] G) (c : G) (x₀ : F) :
    J (x₀ - J.symm (J x₀ + c)) + c = 0 := by
  rw [map_sub, ContinuousLinearEquiv.apply_symm_apply]
  abel

end Implicit

namespace Net

variable {V : Type} [NormedAddCommGroup V] [NormedSpace ℝ V]

/-- The tangent of a linear network is its effective stiffness `1/A` times the
identity: equal along every strain-rate direction, symmetric, and independent
of the elastic history. -/
theorem hasFDerivAt_stress (n : Net ℝ V) (ε : V) :
    HasFDerivAt n.stress (n.compliance⁻¹ • ContinuousLinearMap.id ℝ V) ε := by
  have h : HasFDerivAt (fun e : V => e - n.offset) (ContinuousLinearMap.id ℝ V) ε :=
    (hasFDerivAt_id ε).sub_const n.offset
  exact h.const_smul n.compliance⁻¹

end Net

namespace Composite

/-- The tangent of the root stress of the generated equations is `1/A`. -/
theorem hasDerivAt_root (t : Composite ℝ) (ε : ℝ) :
    HasDerivAt (fun e => (e - (t.law true).2) / (t.law true).1) (1 / (t.law true).1) ε := by
  simpa using HasDerivAt.div_const (HasDerivAt.sub_const (t.law true).2 (hasDerivAt_id ε)) (t.law true).1

end Composite

end Rheology
