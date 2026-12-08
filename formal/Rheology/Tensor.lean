module

public import Mathlib.Tactic

@[expose] public section

namespace Rheology

/-- Tensor-component Voigt order: xx, yy, xy. The missing zz is -xx-yy. -/
abbrev Voigt2 (K : Type) := Fin 3 → K

/-- Tensor-component Voigt order: xx, yy, zz, yz, xz, xy. -/
abbrev Voigt3 (K : Type) := Fin 6 → K

def lift2D {K : Type} [Field K] [CharZero K] (a : Voigt2 K) : Voigt3 K :=
  ![a 0, a 1, -a 0 - a 1, 0, 0, a 2]

def contract3D {K : Type} [Field K] [CharZero K] (a b : Voigt3 K) : K :=
  a 0 * b 0 + a 1 * b 1 + a 2 * b 2 +
    2 * (a 3 * b 3 + a 4 * b 4 + a 5 * b 5)

def invariantSquared3D {K : Type} [Field K] [CharZero K] (a : Voigt3 K) : K :=
  contract3D a a / 2

def invariantSquared2D {K : Type} [Field K] [CharZero K] (a : Voigt2 K) : K :=
  invariantSquared3D (lift2D a)

theorem tensor2D_formula {K : Type} [Field K] [CharZero K] (a : Voigt2 K) :
    invariantSquared2D a =
      (a 0 ^ 2 + a 1 ^ 2 + (-a 0 - a 1) ^ 2) / 2 + a 2 ^ 2 := by
  simp [invariantSquared2D, invariantSquared3D, contract3D, lift2D]
  ring

theorem tensor3D_formula {K : Type} [Field K] [CharZero K] (a : Voigt3 K) :
    invariantSquared3D a =
      (a 0 ^ 2 + a 1 ^ 2 + a 2 ^ 2) / 2 + a 3 ^ 2 + a 4 ^ 2 + a 5 ^ 2 := by
  dsimp [invariantSquared3D, contract3D]
  ring

theorem invariantSquared2D_nonneg (a : Voigt2 ℝ) : 0 ≤ invariantSquared2D a := by
  rw [tensor2D_formula]
  positivity

theorem invariantSquared3D_nonneg (a : Voigt3 ℝ) : 0 ≤ invariantSquared3D a := by
  rw [tensor3D_formula]
  positivity

theorem invariantSquared2D_scale {K : Type} [Field K] [CharZero K] (s : K) (a : Voigt2 K) :
    invariantSquared2D (fun i => s * a i) = s ^ 2 * invariantSquared2D a := by
  simp only [tensor2D_formula]
  ring

theorem invariantSquared3D_scale {K : Type} [Field K] [CharZero K] (s : K) (a : Voigt3 K) :
    invariantSquared3D (fun i => s * a i) = s ^ 2 * invariantSquared3D a := by
  simp only [tensor3D_formula]
  ring

noncomputable def invariant2D (a : Voigt2 ℝ) : ℝ := Real.sqrt (invariantSquared2D a)
noncomputable def invariant3D (a : Voigt3 ℝ) : ℝ := Real.sqrt (invariantSquared3D a)

theorem invariant2D_sq (a : Voigt2 ℝ) :
    invariant2D a ^ 2 = invariantSquared2D a :=
  Real.sq_sqrt (invariantSquared2D_nonneg a)

theorem invariant3D_sq (a : Voigt3 ℝ) :
    invariant3D a ^ 2 = invariantSquared3D a :=
  Real.sq_sqrt (invariantSquared3D_nonneg a)

theorem invariant2D_scale (s : ℝ) (a : Voigt2 ℝ) :
    invariant2D (fun i => s * a i) = |s| * invariant2D a := by
  unfold invariant2D
  rw [invariantSquared2D_scale, Real.sqrt_mul (sq_nonneg s), Real.sqrt_sq_eq_abs]

theorem invariant3D_scale (s : ℝ) (a : Voigt3 ℝ) :
    invariant3D (fun i => s * a i) = |s| * invariant3D a := by
  unfold invariant3D
  rw [invariantSquared3D_scale, Real.sqrt_mul (sq_nonneg s), Real.sqrt_sq_eq_abs]

/-- A scalar is signed; it is not a tensor norm. -/
def scalarInvariant {K : Type} (ε : K) : K := ε

theorem scalarInvariant_signed (ε : ℝ) : scalarInvariant (-ε) = -scalarInvariant ε := rfl

end Rheology
