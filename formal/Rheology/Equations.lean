module

public import Mathlib.Tactic

@[expose] public section

namespace Rheology

/-- A composite as Julia stores it: its own elements (`leafs`, each with the
affine law `ε = a * τ + b`) and its sub-composites (`branches`). Series and
parallel composites alternate with depth; the root is a series composite. -/
inductive Composite (K : Type) where
  | node (leaves : List (K × K)) (branches : List (Composite K))

/-- One generated equation, as Julia's `CompositeEquation`: unknown `x self`,
parent unknown `x parent` (`x 0` is the prescribed strain rate), children
unknowns `x c`. A series equation evaluates strain rates at its stress unknown;
a parallel equation evaluates stresses at its strain-rate unknown. -/
structure Equation (K : Type) where
  parent : ℕ
  children : List ℕ
  self : ℕ
  series : Bool
  leaves : List (K × K)

namespace Composite

variable {K : Type}

mutual
def size : Composite K → ℕ
  | node _ bs => sizeList bs + 1
def sizeList : List (Composite K) → ℕ
  | [] => 0
  | b :: bs => b.size + sizeList bs
end

/-- Indices of the sub-composites' equations when the first one is `s`. -/
def childSelfs : List (Composite K) → ℕ → List ℕ
  | [], _ => []
  | b :: bs, s => s :: childSelfs bs (s + b.size)

mutual
/-- Depth-first preorder generation, mirroring `generate_equations`. -/
def equations : Composite K → ℕ → ℕ → Bool → List (Equation K)
  | node ls bs, p, s, ser =>
      ⟨p, childSelfs bs (s + 1), s, ser, ls⟩ :: equationsList bs s (s + 1) (!ser)
def equationsList : List (Composite K) → ℕ → ℕ → Bool → List (Equation K)
  | [], _, _, _ => []
  | b :: bs, p, s, ser => b.equations p s ser ++ equationsList bs p (s + b.size) ser
end

/-- Sum of the element contributions at the equation's own unknown `v`:
strain rates for a series equation, stresses for a parallel one. -/
def leafSum [Field K] : Bool → List (K × K) → K → K
  | true, ls, v => (ls.map fun l => l.1 * v + l.2).sum
  | false, ls, v => (ls.map fun l => (v - l.2) / l.1).sum

def residual [Field K] (x : ℕ → K) (e : Equation K) : K :=
  leafSum e.series e.leaves (x e.self) + (e.children.map x).sum - x e.parent

mutual
/-- Effective law `(A, B)` of a composite: strain rate `= A * stress + B`. For
a list of branches, the sums the parent needs: `(Σ A, Σ B)` for parallel
branches of a series parent, `(Σ 1/A, Σ B/A)` for series branches of a
parallel parent. -/
def law [Field K] : Composite K → Bool → K × K
  | node ls bs, true =>
      ((ls.map (·.1)).sum + (lawList bs false).1, (ls.map (·.2)).sum + (lawList bs false).2)
  | node ls bs, false =>
      let S := (ls.map fun l => 1 / l.1).sum + (lawList bs true).1
      (1 / S, ((ls.map fun l => l.2 / l.1).sum + (lawList bs true).2) / S)
def lawList [Field K] : List (Composite K) → Bool → K × K
  | [], _ => (0, 0)
  | b :: bs, true =>
      (1 / (b.law true).1 + (lawList bs true).1, (b.law true).2 / (b.law true).1 + (lawList bs true).2)
  | b :: bs, false => ((b.law false).1 + (lawList bs false).1, (b.law false).2 + (lawList bs false).2)
end

mutual
/-- Every element has positive compliance and every composite is nonempty. -/
def Positive : Composite ℝ → Prop
  | node ls bs => (∀ l ∈ ls, 0 < l.1) ∧ (ls ≠ [] ∨ bs ≠ []) ∧ PositiveList bs
def PositiveList : List (Composite ℝ) → Prop
  | [] => True
  | b :: bs => b.Positive ∧ PositiveList bs
end

/-! ### Indices -/

mutual
theorem selfs_equations (t : Composite K) (p s : ℕ) (ser : Bool) :
    (t.equations p s ser).map (·.self) = List.range' s t.size := by
  match t with
  | node ls bs =>
      simp only [equations, List.map_cons, size, selfs_equationsList bs s (s + 1) (!ser)]
      rw [List.range'_succ]
theorem selfs_equationsList (bs : List (Composite K)) (p s : ℕ) (ser : Bool) :
    (equationsList bs p s ser).map (·.self) = List.range' s (sizeList bs) := by
  match bs with
  | [] => simp [equationsList, sizeList]
  | b :: bs =>
      simp only [equationsList, List.map_append, selfs_equations b p s ser,
        selfs_equationsList bs p (s + b.size) ser, sizeList]
      rw [List.range'_append_1]
end

/-- The equation indices are `s, s+1, …`: distinct, and equal to the position
of the equation in the generated list (offset by `s`). -/
theorem selfs_root (t : Composite K) :
    (t.equations 0 1 true).map (·.self) = List.range' 1 t.size :=
  selfs_equations t 0 1 true

mutual
theorem parent_lt_self (t : Composite K) (p s : ℕ) (ser : Bool) (h : p < s) :
    ∀ e ∈ t.equations p s ser, e.parent < e.self := by
  match t with
  | node ls bs =>
      intro e he
      simp only [equations, List.mem_cons] at he
      rcases he with rfl | he
      · exact h
      · exact parent_lt_selfList bs s (s + 1) (!ser) (Nat.lt_succ_self s) e he
theorem parent_lt_selfList (bs : List (Composite K)) (p s : ℕ) (ser : Bool) (h : p < s) :
    ∀ e ∈ equationsList bs p s ser, e.parent < e.self := by
  match bs with
  | [] => simp [equationsList]
  | b :: bs =>
      intro e he
      simp only [equationsList, List.mem_append] at he
      rcases he with he | he
      · exact parent_lt_self b p s ser h e he
      · exact parent_lt_selfList bs p (s + b.size) ser (by omega) e he
end

/-! ### Soundness: vanishing residuals give the network law -/

theorem leafSum_series (ls : List (ℝ × ℝ)) (v : ℝ) :
    leafSum true ls v = (ls.map (·.1)).sum * v + (ls.map (·.2)).sum := by
  induction ls with
  | nil => simp [leafSum]
  | cons l ls ih =>
      simp only [leafSum, List.map_cons, List.sum_cons] at ih ⊢
      rw [ih]
      ring

theorem leafSum_parallel (ls : List (ℝ × ℝ)) (v : ℝ) :
    leafSum false ls v = v * (ls.map fun l => 1 / l.1).sum - (ls.map fun l => l.2 / l.1).sum := by
  induction ls with
  | nil => simp [leafSum]
  | cons l ls ih =>
      simp only [leafSum, List.map_cons, List.sum_cons] at ih ⊢
      rw [ih]
      ring

theorem sum_pos_of_pos (ls : List (ℝ × ℝ)) (f : ℝ × ℝ → ℝ) (hf : ∀ l ∈ ls, 0 < f l) :
    0 ≤ (ls.map f).sum ∧ (ls ≠ [] → 0 < (ls.map f).sum) := by
  induction ls with
  | nil => simp
  | cons l ls ih =>
      have hl := hf l (by simp)
      have := (ih fun l' hl' => hf l' (by simp [hl'])).1
      simp only [List.map_cons, List.sum_cons]
      exact ⟨by linarith, fun _ => by linarith⟩

mutual
theorem law_pos (t : Composite ℝ) (ht : t.Positive) (ser : Bool) : 0 < (t.law ser).1 := by
  match t, ht with
  | node ls bs, ⟨hl, hne, hbs⟩ =>
      cases ser with
      | true =>
          have h1 := sum_pos_of_pos ls (·.1) hl
          have h2 := lawList_pos bs hbs false
          simp only [law]
          rcases hne with hne | hne
          · linarith [h1.2 hne, h2.1]
          · linarith [h1.1, h2.2 hne]
      | false =>
          have h1 := sum_pos_of_pos ls (fun l => 1 / l.1) fun l hl' => by
            have := hl l hl'
            positivity
          have h2 := lawList_pos bs hbs true
          simp only [law]
          have : 0 < (ls.map fun l => 1 / l.1).sum + (lawList bs true).1 := by
            rcases hne with hne | hne
            · linarith [h1.2 hne, h2.1]
            · linarith [h1.1, h2.2 hne]
          positivity
theorem lawList_pos (bs : List (Composite ℝ)) (hbs : PositiveList bs) (ser : Bool) :
    0 ≤ (lawList bs ser).1 ∧ (bs ≠ [] → 0 < (lawList bs ser).1) := by
  match bs, hbs with
  | [], _ => simp [lawList]
  | b :: bs, ⟨hb, hbs⟩ =>
      have hA := law_pos b hb ser
      have ih := (lawList_pos bs hbs ser).1
      cases ser with
      | true =>
          have : 0 < 1 / (b.law true).1 := by positivity
          simp only [lawList]
          exact ⟨by linarith, fun _ => by linarith⟩
      | false =>
          simp only [lawList]
          exact ⟨by linarith, fun _ => by linarith⟩
end

mutual
/-- Every composite, at its position, has a nonzero effective compliance: the
hypothesis of soundness and completeness. Holds when all compliances are
positive (`Positive`, deviatoric equations) or all negative (`Negative`,
volumetric equations, whose elements have `θ = -(P - P₀)/(KΔt)`). -/
def NonDeg [Field K] : Composite K → Bool → Prop
  | node ls bs, ser => ((node ls bs).law ser).1 ≠ 0 ∧ NonDegList bs (!ser)
def NonDegList [Field K] : List (Composite K) → Bool → Prop
  | [], _ => True
  | b :: bs, ser => b.NonDeg ser ∧ NonDegList bs ser
end

theorem NonDeg.law_ne {t : Composite ℝ} {ser : Bool} (h : t.NonDeg ser) : (t.law ser).1 ≠ 0 := by
  match t, h with
  | node _ _, ⟨h, _⟩ => exact h

mutual
theorem positive_nonDeg (t : Composite ℝ) (ht : t.Positive) (ser : Bool) : t.NonDeg ser := by
  match t, ht with
  | node ls bs, ⟨hl, hne, hbs⟩ =>
      exact ⟨(law_pos (node ls bs) ⟨hl, hne, hbs⟩ ser).ne', positiveList_nonDegList bs hbs (!ser)⟩
theorem positiveList_nonDegList (bs : List (Composite ℝ)) (hbs : PositiveList bs) (ser : Bool) :
    NonDegList bs ser := by
  match bs, hbs with
  | [], _ => trivial
  | b :: bs, ⟨hb, hbs⟩ => exact ⟨positive_nonDeg b hb ser, positiveList_nonDegList bs hbs ser⟩
end

mutual
/-- Every element has negative compliance and every composite is nonempty. -/
def Negative : Composite ℝ → Prop
  | node ls bs => (∀ l ∈ ls, l.1 < 0) ∧ (ls ≠ [] ∨ bs ≠ []) ∧ NegativeList bs
def NegativeList : List (Composite ℝ) → Prop
  | [] => True
  | b :: bs => b.Negative ∧ NegativeList bs
end

theorem sum_neg_of_neg (ls : List (ℝ × ℝ)) (f : ℝ × ℝ → ℝ) (hf : ∀ l ∈ ls, f l < 0) :
    (ls.map f).sum ≤ 0 ∧ (ls ≠ [] → (ls.map f).sum < 0) := by
  induction ls with
  | nil => simp
  | cons l ls ih =>
      have hl := hf l (by simp)
      have := (ih fun l' hl' => hf l' (by simp [hl'])).1
      simp only [List.map_cons, List.sum_cons]
      exact ⟨by linarith, fun _ => by linarith⟩

mutual
theorem law_neg (t : Composite ℝ) (ht : t.Negative) (ser : Bool) : (t.law ser).1 < 0 := by
  match t, ht with
  | node ls bs, ⟨hl, hne, hbs⟩ =>
      cases ser with
      | true =>
          have h1 := sum_neg_of_neg ls (·.1) hl
          have h2 := lawList_neg bs hbs false
          simp only [law]
          rcases hne with hne | hne
          · linarith [h1.2 hne, h2.1]
          · linarith [h1.1, h2.2 hne]
      | false =>
          have h1 := sum_neg_of_neg ls (fun l => 1 / l.1) fun l hl' => by
            have := hl l hl'
            exact one_div_neg.2 this
          have h2 := lawList_neg bs hbs true
          simp only [law]
          have : (ls.map fun l => 1 / l.1).sum + (lawList bs true).1 < 0 := by
            rcases hne with hne | hne
            · linarith [h1.2 hne, h2.1]
            · linarith [h1.1, h2.2 hne]
          exact one_div_neg.2 this
theorem lawList_neg (bs : List (Composite ℝ)) (hbs : NegativeList bs) (ser : Bool) :
    (lawList bs ser).1 ≤ 0 ∧ (bs ≠ [] → (lawList bs ser).1 < 0) := by
  match bs, hbs with
  | [], _ => simp [lawList]
  | b :: bs, ⟨hb, hbs⟩ =>
      have hA := law_neg b hb ser
      have ih := (lawList_neg bs hbs ser).1
      cases ser with
      | true =>
          have : 1 / (b.law true).1 < 0 := one_div_neg.2 hA
          simp only [lawList]
          exact ⟨by linarith, fun _ => by linarith⟩
      | false =>
          simp only [lawList]
          exact ⟨by linarith, fun _ => by linarith⟩
end

mutual
theorem negative_nonDeg (t : Composite ℝ) (ht : t.Negative) (ser : Bool) : t.NonDeg ser := by
  match t, ht with
  | node ls bs, ⟨hl, hne, hbs⟩ =>
      exact ⟨(law_neg (node ls bs) ⟨hl, hne, hbs⟩ ser).ne, negativeList_nonDegList bs hbs (!ser)⟩
theorem negativeList_nonDegList (bs : List (Composite ℝ)) (hbs : NegativeList bs) (ser : Bool) :
    NonDegList bs ser := by
  match bs, hbs with
  | [], _ => trivial
  | b :: bs, ⟨hb, hbs⟩ => exact ⟨negative_nonDeg b hb ser, negativeList_nonDegList bs hbs ser⟩
end

/-- The strain rate and stress of a composite whose equation has unknown `x s`
and parent unknown `x p`. -/
def rateOf (x : ℕ → ℝ) (p s : ℕ) : Bool → ℝ
  | true => x p
  | false => x s

def stressOf (x : ℕ → ℝ) (p s : ℕ) : Bool → ℝ
  | true => x s
  | false => x p

/-- Sum of the children unknowns implied by their laws, given the parent
unknown `v`: series children sum to `(Σ 1/A) v - Σ B/A`; parallel children to
`(Σ A) v + Σ B`. -/
noncomputable def childLaw (bs : List (Composite ℝ)) : Bool → ℝ → ℝ
  | true, v => (lawList bs true).1 * v - (lawList bs true).2
  | false, v => (lawList bs false).1 * v + (lawList bs false).2

mutual
/-- If every generated residual of a composite vanishes, the composite obeys its
effective law. -/
theorem sound (t : Composite ℝ) (p s : ℕ) (ser : Bool) (ht : t.NonDeg ser) (x : ℕ → ℝ)
    (h : ∀ e ∈ t.equations p s ser, residual x e = 0) :
    rateOf x p s ser = (t.law ser).1 * stressOf x p s ser + (t.law ser).2 := by
  match t, ht with
  | node ls bs, ⟨hA, hbs⟩ =>
      have hself := h _ List.mem_cons_self
      have hrest : ∀ e ∈ equationsList bs s (s + 1) (!ser), residual x e = 0 :=
        fun e he => h e (List.mem_cons_of_mem _ he)
      have hc := soundList bs s (s + 1) (!ser) hbs x hrest
      simp only [residual] at hself
      cases ser with
      | true =>
          simp only [Bool.not_true, childLaw] at hc
          simp only [rateOf, stressOf, law]
          rw [leafSum_series, hc] at hself
          linarith
      | false =>
          simp only [Bool.not_false, childLaw] at hc
          simp only [rateOf, stressOf]
          simp only [law] at hA ⊢
          rw [leafSum_parallel, hc] at hself
          have hS : (ls.map fun l => 1 / l.1).sum + (lawList bs true).1 ≠ 0 := by
            simpa using hA
          field_simp
          linarith
/-- The children unknowns of a composite with unknown `x p` obey `childLaw`. -/
theorem soundList (bs : List (Composite ℝ)) (p s : ℕ) (ser : Bool) (hbs : NonDegList bs ser)
    (x : ℕ → ℝ) (h : ∀ e ∈ equationsList bs p s ser, residual x e = 0) :
    ((childSelfs bs s).map x).sum = childLaw bs ser (x p) := by
  match bs, hbs with
  | [], _ => cases ser <;> simp [childSelfs, lawList, childLaw]
  | b :: bs, ⟨hb, hbs⟩ =>
      have h1 : ∀ e ∈ b.equations p s ser, residual x e = 0 :=
        fun e he => h e (by simp [equationsList, he])
      have h2 : ∀ e ∈ equationsList bs p (s + b.size) ser, residual x e = 0 :=
        fun e he => h e (by simp [equationsList, he])
      have hb' := sound b p s ser hb x h1
      have ih := soundList bs p (s + b.size) ser hbs x h2
      have hA := hb.law_ne
      simp only [childSelfs, List.map_cons, List.sum_cons]
      cases ser with
      | true =>
          simp only [rateOf, stressOf, childLaw] at hb' ih ⊢
          simp only [lawList]
          rw [ih]
          field_simp
          linarith
      | false =>
          simp only [rateOf, stressOf, childLaw] at hb' ih ⊢
          simp only [lawList]
          rw [ih, hb']
          ring
end

/-- A converged solve of the generated system, with `x 0` the prescribed strain
rate, satisfies the network law at the root; hence its stress is unique. -/
theorem sound_root (t : Composite ℝ) (ht : t.Positive) (x : ℕ → ℝ)
    (h : ∀ e ∈ t.equations 0 1 true, residual x e = 0) :
    x 1 = (x 0 - (t.law true).2) / (t.law true).1 := by
  have := sound t 0 1 true (positive_nonDeg t ht true) x h
  have hA := ne_of_gt (law_pos t ht true)
  simp only [rateOf, stressOf] at this
  field_simp
  linarith

/-! ### Completeness: the generated system has a root -/

/-- The unknown of a composite whose parent unknown is `v`: the stress
`(v - B)/A` of a series composite, the strain rate `A v + B` of a parallel one. -/
def val [Field K] (t : Composite K) : Bool → K → K
  | true, v => (v - (t.law true).2) / (t.law true).1
  | false, v => (t.law false).1 * v + (t.law false).2

mutual
/-- The root of the equations of a composite with first index `s` and parent
unknown `v`: entry `i` is the unknown of the composite whose equation has
index `i` (meaningful for `s ≤ i < s + size`). -/
def vals [Field K] : Composite K → Bool → ℕ → K → ℕ → K
  | node ls bs, ser, s, v, i =>
      if i = s then (node ls bs).val ser v
      else valsList bs (!ser) (s + 1) ((node ls bs).val ser v) i
def valsList [Field K] : List (Composite K) → Bool → ℕ → K → ℕ → K
  | [], _, _, _, _ => 0
  | b :: bs, ser, s, w, i =>
      if i < s + b.size then b.vals ser s w i else valsList bs ser (s + b.size) w i
end

theorem size_pos (t : Composite K) : 0 < t.size := by
  match t with
  | node _ _ => simp [size]

theorem vals_self [Field K] (t : Composite K) (ser : Bool) (s : ℕ) (v : K) :
    t.vals ser s v s = t.val ser v := by
  match t with
  | node _ _ => simp [vals]

/-- At the root values, the children unknowns sum to `childLaw`. -/
theorem childSum (bs : List (Composite ℝ)) (ser : Bool) (s : ℕ) (w : ℝ) (x : ℕ → ℝ)
    (hx : ∀ i, s ≤ i → i < s + sizeList bs → x i = valsList bs ser s w i) :
    ((childSelfs bs s).map x).sum = childLaw bs ser w := by
  induction bs generalizing s with
  | nil => cases ser <;> simp [childSelfs, childLaw, lawList]
  | cons b bs ih =>
      have hb := size_pos b
      have h0 : x s = b.val ser w := by
        rw [hx s le_rfl (by simp only [sizeList]; omega)]
        simp only [valsList, ite_eq_left (show s < s + b.size by omega), vals_self]
      have hrest := ih (s + b.size) fun i h1 h2 => by
        rw [hx i (by omega) (by simp only [sizeList]; omega)]
        simp only [valsList, ite_eq_right (show ¬ i < s + b.size by omega)]
      simp only [childSelfs, List.map_cons, List.sum_cons, h0, hrest]
      cases ser <;> simp only [val, childLaw, lawList] <;> ring

mutual
/-- Every residual vanishes at the root values. -/
theorem complete (t : Composite ℝ) (p s : ℕ) (ser : Bool) (ht : t.NonDeg ser) (v : ℝ)
    (x : ℕ → ℝ) (hp : x p = v) (hx : ∀ i, s ≤ i → i < s + t.size → x i = t.vals ser s v i) :
    ∀ e ∈ t.equations p s ser, residual x e = 0 := by
  match t, ht with
  | node ls bs, ⟨hA, hbs⟩ =>
      have hs : x s = (node ls bs).val ser v := by
        rw [hx s le_rfl (by simp only [size]; omega), vals_self]
      have hxc : ∀ i, s + 1 ≤ i → i < s + 1 + sizeList bs →
          x i = valsList bs (!ser) (s + 1) ((node ls bs).val ser v) i := fun i h1 h2 => by
        rw [hx i (by omega) (by simp only [size]; omega)]
        simp only [vals, ite_eq_right (show i ≠ s by omega)]
      intro e he
      simp only [equations, List.mem_cons] at he
      rcases he with rfl | he
      · simp only [residual]
        rw [childSum bs (!ser) (s + 1) _ x hxc, hs, hp]
        cases ser with
        | true =>
            simp only [Bool.not_true, childLaw, val, leafSum_series]
            simp only [law] at hA ⊢
            field_simp
            ring
        | false =>
            simp only [Bool.not_false, childLaw, val, leafSum_parallel]
            simp only [law] at hA ⊢
            have hS : (ls.map fun l => 1 / l.1).sum + (lawList bs true).1 ≠ 0 := by
              simpa using hA
            field_simp
            ring
      · exact completeList bs s (s + 1) (!ser) hbs _ x hs hxc e he
theorem completeList (bs : List (Composite ℝ)) (p s : ℕ) (ser : Bool) (hbs : NonDegList bs ser)
    (w : ℝ) (x : ℕ → ℝ) (hp : x p = w)
    (hx : ∀ i, s ≤ i → i < s + sizeList bs → x i = valsList bs ser s w i) :
    ∀ e ∈ equationsList bs p s ser, residual x e = 0 := by
  match bs, hbs with
  | [], _ => simp [equationsList]
  | b :: bs, ⟨hb, hbs⟩ =>
      intro e he
      simp only [equationsList, List.mem_append] at he
      rcases he with he | he
      · refine complete b p s ser hb w x hp (fun i h1 h2 => ?_) e he
        rw [hx i h1 (by simp only [sizeList]; omega)]
        simp only [valsList, ite_eq_left h2]
      · refine completeList bs p (s + b.size) ser hbs w x hp (fun i h1 h2 => ?_) e he
        rw [hx i (by omega) (by simp only [sizeList]; omega)]
        simp only [valsList, ite_eq_right (show ¬ i < s + b.size by omega)]
end

/-- The generated system has a root for every prescribed strain rate `ε`; by
`sound_root` its stress is unique. -/
theorem exists_root (t : Composite ℝ) (ht : t.Positive) (ε : ℝ) :
    ∃ x : ℕ → ℝ, x 0 = ε ∧ ∀ e ∈ t.equations 0 1 true, residual x e = 0 :=
  ⟨fun i => if i = 0 then ε else t.vals true 1 ε i, by simp,
    complete t 0 1 true (positive_nonDeg t ht true) ε _ (by simp) fun i h1 _ => by simp [show i ≠ 0 by omega]⟩

/-- The deviatoric equations of `t` (indices `1, …, t.size`, input `ε`) and the
volumetric equations of `u` (indices from `t.size + 1`, input `θ`) together have
a root. In both passes parent index `0` denotes the prescribed input. -/
theorem exists_root_two (t u : Composite ℝ) (ht : t.NonDeg true) (hu : u.NonDeg true) (ε θ : ℝ) :
    ∃ x : ℕ → ℝ, (∀ e ∈ t.equations 0 1 true, residual (Function.update x 0 ε) e = 0) ∧
      ∀ e ∈ u.equations 0 (t.size + 1) true, residual (Function.update x 0 θ) e = 0 := by
  refine ⟨fun i => if i < t.size + 1 then t.vals true 1 ε i else u.vals true (t.size + 1) θ i,
    complete t 0 1 true ht ε _ (by simp) fun i h1 h2 => ?_,
    complete u 0 (t.size + 1) true hu θ _ (by simp) fun i h1 h2 => ?_⟩
  · simp [Function.update, show i ≠ 0 by omega, show i < t.size + 1 by omega]
  · simp [Function.update, show i ≠ 0 by omega, show ¬ i < t.size + 1 by omega]

/-- Any root of both passes has the unique stress `(ε - B_t)/A_t` and pressure
unknown `(θ - B_u)/A_u`. -/
theorem sound_two (t u : Composite ℝ) (ht : t.NonDeg true) (hu : u.NonDeg true) (ε θ : ℝ)
    (x : ℕ → ℝ) (h₁ : ∀ e ∈ t.equations 0 1 true, residual (Function.update x 0 ε) e = 0)
    (h₂ : ∀ e ∈ u.equations 0 (t.size + 1) true, residual (Function.update x 0 θ) e = 0) :
    x 1 = (ε - (t.law true).2) / (t.law true).1 ∧
      x (t.size + 1) = (θ - (u.law true).2) / (u.law true).1 := by
  have e₁ := sound t 0 1 true ht _ h₁
  have e₂ := sound u 0 (t.size + 1) true hu _ h₂
  simp only [rateOf, stressOf, Function.update_self,
    Function.update_of_ne (show (1 : ℕ) ≠ 0 by omega),
    Function.update_of_ne (show t.size + 1 ≠ 0 by omega)] at e₁ e₂
  have hA := ht.law_ne
  have hB := hu.law_ne
  constructor
  · field_simp
    linarith
  · field_simp
    linarith

end Composite

end Rheology
