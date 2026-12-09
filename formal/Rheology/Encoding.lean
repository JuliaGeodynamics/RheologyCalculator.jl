module

public import Rheology.Equations
public import Rheology.History

@[expose] public section

/-!
The n-ary composites of the equation generator and the binary networks of the
constitutive theory describe the same material: encoding a composite as
right-nested binary series and parallel networks preserves its effective law
`ε = A τ + B`.
-/

namespace Rheology

namespace Net

variable {V : Type} [AddCommGroup V] [Module ℝ V]

omit [AddCommGroup V] [Module ℝ V] in
theorem compliance_seriesOf (m : Net ℝ V) (ms : List (Net ℝ V)) :
    (seriesOf m ms).compliance = m.compliance + (ms.map compliance).sum := by
  induction ms generalizing m with
  | nil => simp [seriesOf]
  | cons k ks ih => simp only [seriesOf, compliance, ih, List.map_cons, List.sum_cons]

theorem offset_seriesOf (m : Net ℝ V) (ms : List (Net ℝ V)) :
    (seriesOf m ms).offset = m.offset + (ms.map offset).sum := by
  induction ms generalizing m with
  | nil => simp [seriesOf]
  | cons k ks ih => simp only [seriesOf, offset, ih, List.map_cons, List.sum_cons]

omit [AddCommGroup V] [Module ℝ V] in
theorem positive_seriesOf (m : Net ℝ V) (ms : List (Net ℝ V))
    (hm : m.Positive) (hms : ∀ k ∈ ms, k.Positive) : (seriesOf m ms).Positive := by
  induction ms generalizing m with
  | nil => exact hm
  | cons k ks ih =>
      exact ⟨hm, ih k (hms k (by simp)) fun j hj => hms j (by simp [hj])⟩

omit [AddCommGroup V] [Module ℝ V] in
/-- Stiffnesses add in parallel. -/
theorem inv_compliance_parallelOf (m : Net ℝ V) (ms : List (Net ℝ V)) :
    (parallelOf m ms).compliance⁻¹ = m.compliance⁻¹ + (ms.map (·.compliance⁻¹)).sum := by
  induction ms generalizing m with
  | nil => simp [parallelOf]
  | cons k ks ih =>
      simp only [parallelOf, compliance, inv_inv, List.map_cons, List.sum_cons]
      rw [← ih]

/-- Stiffness-weighted offsets add in parallel. -/
theorem moment_offset_parallelOf (m : Net ℝ V) (ms : List (Net ℝ V))
    (hm : m.Positive) (hms : ∀ k ∈ ms, k.Positive) :
    (parallelOf m ms).compliance⁻¹ • (parallelOf m ms).offset =
      m.compliance⁻¹ • m.offset + (ms.map fun k => k.compliance⁻¹ • k.offset).sum := by
  induction ms generalizing m with
  | nil => simp [parallelOf]
  | cons k ks ih =>
      have hk := hms k (by simp)
      have hks : ∀ j ∈ ks, j.Positive := fun j hj => hms j (by simp [hj])
      have hr := positive_parallelOf k ks hk hks
      have := compliance_pos m hm
      have := compliance_pos _ hr
      have hS : m.compliance⁻¹ + (parallelOf k ks).compliance⁻¹ ≠ 0 := by positivity
      simp only [parallelOf, compliance, offset, inv_inv, smul_smul, mul_inv_cancel₀ hS, one_smul,
        List.map_cons, List.sum_cons]
      rw [← ih k hk hks]

end Net

namespace Composite

open Net

/-- Members joined in series (`true`) or in parallel (`false`). -/
def combine {K : Type} [Field K] : Bool → List (Net K K) → Net K K
  | _, [] => .leaf 0 0
  | true, m :: ms => seriesOf m ms
  | false, m :: ms => parallelOf m ms

mutual
/-- The binary network of a composite: its leafs, then its branches, joined in
series or in parallel. -/
def toNet {K : Type} [Field K] : Composite K → Bool → Net K K
  | node ls bs, ser => combine ser (ls.map (fun l => .leaf l.1 l.2) ++ toNetList bs (!ser))
def toNetList {K : Type} [Field K] : List (Composite K) → Bool → List (Net K K)
  | [], _ => []
  | b :: bs, ser => toNet b ser :: toNetList bs ser
end

/-- What a parent sees of a list of members: `(Σ A, Σ B)` for members in
series, `(Σ 1/A, Σ B/A)` for members in parallel (the shape of `lawList`). -/
noncomputable def sums : Bool → List (Net ℝ ℝ) → ℝ × ℝ
  | true, ns => ((ns.map (·.compliance⁻¹)).sum, (ns.map fun n => n.compliance⁻¹ * n.offset).sum)
  | false, ns => ((ns.map (·.compliance)).sum, (ns.map (·.offset)).sum)

theorem sums_append (ser : Bool) (as bs : List (Net ℝ ℝ)) :
    sums ser (as ++ bs) = ((sums ser as).1 + (sums ser bs).1, (sums ser as).2 + (sums ser bs).2) := by
  cases ser <;> simp [sums]

theorem sums_leafs (ser : Bool) (ls : List (ℝ × ℝ)) :
    sums ser (ls.map fun l => .leaf l.1 l.2) =
      if ser then ((ls.map fun l => 1 / l.1).sum, (ls.map fun l => l.2 / l.1).sum)
      else ((ls.map (·.1)).sum, (ls.map (·.2)).sum) := by
  cases ser <;> simp [sums, Function.comp_def, compliance, offset, div_eq_inv_mul]

theorem combine_true (ns : List (Net ℝ ℝ)) (hne : ns ≠ []) (hp : ∀ n ∈ ns, n.Positive) :
    (combine true ns).Positive ∧ (combine true ns).compliance = (sums false ns).1 ∧
      (combine true ns).offset = (sums false ns).2 := by
  match ns, hne with
  | m :: ms, _ =>
      refine ⟨positive_seriesOf m ms (hp m (by simp)) fun k hk => hp k (by simp [hk]), ?_, ?_⟩
      · simp [combine, sums, compliance_seriesOf]
      · simp [combine, sums, offset_seriesOf]

theorem combine_false (ns : List (Net ℝ ℝ)) (hne : ns ≠ []) (hp : ∀ n ∈ ns, n.Positive) :
    (combine false ns).Positive ∧ (combine false ns).compliance⁻¹ = (sums true ns).1 ∧
      (combine false ns).compliance⁻¹ * (combine false ns).offset = (sums true ns).2 := by
  match ns, hne with
  | m :: ms, _ =>
      have hm := hp m (by simp)
      have hms : ∀ k ∈ ms, k.Positive := fun k hk => hp k (by simp [hk])
      refine ⟨positive_parallelOf m ms hm hms, ?_, ?_⟩
      · simp [combine, sums, inv_compliance_parallelOf]
      · have := moment_offset_parallelOf m ms hm hms
        simp only [smul_eq_mul] at this
        simp [combine, sums, this]

theorem length_toNetList {K : Type} [Field K] (bs : List (Composite K)) (ser : Bool) :
    (toNetList bs ser).length = bs.length := by
  induction bs with
  | nil => rfl
  | cons b bs ih => simp [toNetList, ih]

mutual
/-- The binary encoding of a composite is a well-formed network with the
composite's effective law: compliance `A` and offset `B` of `law`. -/
theorem toNet_law (t : Composite ℝ) (ht : t.Positive) (ser : Bool) :
    (t.toNet ser).Positive ∧ (t.toNet ser).compliance = (t.law ser).1 ∧
      (t.toNet ser).offset = (t.law ser).2 := by
  match t, ht with
  | node ls bs, ⟨hl, hne, hbs⟩ =>
      have ⟨hpos, hsum⟩ := toNetList_law bs hbs (!ser)
      have hmem : ∀ n ∈ ls.map (fun l => (Net.leaf l.1 l.2 : Net ℝ ℝ)) ++ toNetList bs (!ser),
          n.Positive := by
        intro n hn
        simp only [List.mem_append, List.mem_map] at hn
        rcases hn with ⟨l, hl', rfl⟩ | hn
        · exact hl l hl'
        · exact hpos n hn
      have hne' : ls.map (fun l => (Net.leaf l.1 l.2 : Net ℝ ℝ)) ++ toNetList bs (!ser) ≠ [] := by
        intro h
        rcases hne with h' | h'
        · exact h' (by simpa using (List.append_eq_nil_iff.1 h).1)
        · have := congrArg List.length (List.append_eq_nil_iff.1 h).2
          simp [length_toNetList] at this
          exact h' this
      cases ser with
      | true =>
          have ⟨hp, hc, ho⟩ := combine_true _ hne' hmem
          simp only [Bool.not_true] at hsum
          simp only [toNet, law]
          simp only [Bool.not_true] at hc ho
          rw [sums_append, sums_leafs, hsum] at hc ho
          exact ⟨hp, by simpa using hc, by simpa using ho⟩
      | false =>
          have ⟨hp, hc, ho⟩ := combine_false _ hne' hmem
          simp only [Bool.not_false] at hsum
          simp only [Bool.not_false] at hc ho
          rw [sums_append, sums_leafs, hsum] at hc ho
          simp only [ite_true] at hc ho
          simp only [Bool.not_false] at hp
          have hA := compliance_pos _ hp
          simp only [toNet, law, Bool.not_false]
          refine ⟨hp, ?_, ?_⟩
          · rw [one_div, ← hc, inv_inv]
          · rw [← hc, ← ho]
            field_simp
theorem toNetList_law (bs : List (Composite ℝ)) (hbs : PositiveList bs) (ser : Bool) :
    (∀ n ∈ toNetList bs ser, n.Positive) ∧ sums ser (toNetList bs ser) = lawList bs ser := by
  match bs, hbs with
  | [], _ => cases ser <;> simp [toNetList, sums, lawList]
  | b :: bs, ⟨hb, hbs⟩ =>
      have ⟨hp, hc, ho⟩ := toNet_law b hb ser
      have ⟨hps, hs⟩ := toNetList_law bs hbs ser
      refine ⟨fun n hn => ?_, ?_⟩
      · simp only [toNetList, List.mem_cons] at hn
        rcases hn with rfl | hn
        · exact hp
        · exact hps n hn
      · cases ser <;> simp only [toNetList, sums, List.map_cons, List.sum_cons, lawList] at hs ⊢ <;>
          rw [← hs, hc, ho]
        simp [div_eq_inv_mul]
end

/-- The stress of the binary encoding equals the root stress of the generated
equations (`sound_root`). -/
theorem toNet_stress (t : Composite ℝ) (ht : t.Positive) (ε : ℝ) :
    (t.toNet true).stress ε = (ε - (t.law true).2) / (t.law true).1 := by
  have ⟨_, hc, ho⟩ := toNet_law t ht true
  rw [stress, hc, ho, smul_eq_mul, div_eq_inv_mul]

end Composite

end Rheology
