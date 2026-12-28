import SharedPacket

noncomputable section
open Real Study677
open Complex (I)
open scoped Classical ComplexConjugate Topology
namespace Shared

variable {d : ℕ}

/-- Interpolation data for a common launch with a prescribed number of turns. -/
def data (d : ℕ) (A : Finset ℂ) (i : Fin d) :=
  ∑ a ∈ sites d, (sign A a:ℂ) * (a⁻¹)^i.val

def patch (d : ℕ) (A : Finset ℂ) (x : ℝ) :=
  ∑ i : Fin d, data d A i * rot x ^ i.val

theorem patch_site (hd : 0 < d) (A : Finset ℂ) (x : ℝ) (h : rot x ∈ sites d) :
    patch d A x = (sign A (rot x):ℂ)*d := by
  unfold patch data
  simp only [Finset.sum_mul,mul_assoc]
  rw [Finset.sum_comm]
  simp_rw [← Finset.mul_sum]
  rw [Finset.sum_eq_single_of_mem _ h]
  · rw [delta_sum hd h h,if_pos rfl]
  · intro a ha ne
    rw [delta_sum hd ha h,if_neg ne,mul_zero]

def seed (d : ℕ) (t : ℝ) (A : Finset ℂ) : Packet where
  Idx := Bool ⊕ Fin d
  fin := inferInstance
  k := Sum.elim (fun v => if v then (d:ℤ) else 0) (fun i => i.val)
  amp := Sum.elim (fun v _ => if v then rot ((d:ℝ)^2*t) else -1)
    (fun i e => (e:ℂ)^2 * data d A i * tone (d*t) i.val)
  tag _ _ := 1
  ct := by
    rintro (v|i)
    · exact continuous_const
    · simp only [Sum.elim_inr]
      fun_prop
  sq := by simp

def tail (d : ℕ) (t : ℝ) (A : Finset ℂ) (φ : ℤ → ℂ) :=
  ∑ i : Fin d, data d A i * tone (d*t) i.val * φ i.val

theorem seed_act (t : ℝ) (A S : Finset ℂ) (e : ℝ) (φ : ℤ → ℂ) :
    (seed d t A).act S e φ = baseTest t d φ + (e:ℂ)^2 * tail d t A φ := by
  unfold Packet.act
  change (∑ i : Bool ⊕ Fin d, _) = _
  rw [Fintype.sum_sum_type,Fintype.sum_bool]
  simp [seed,tail,baseTest,Finset.mul_sum,mul_assoc,sub_eq_add_neg]

theorem seed_start (t : ℝ) (A S : Finset ℂ) (e x : ℝ) :
    (seed d t A).field S e 0 x = rot (x+d*t)^d-1 + (e:ℂ)^2 * patch d A (x+d*t) := by
  have eq : rot ((d:ℝ)^2*t) = rot (d*t)^d := by
    rw [← tone_nat,tone]
    push_cast
    ring_nf
  unfold Packet.field
  rw [seed_act]
  simp only [tail,patch,baseTest,kern_zero,tone_nat,eq,rot_add,mul_pow]
  have ht : tone x 0 = 1 := by simp [tone,rot_zero]
  rw [ht]
  congr 2
  · ring
  · apply Finset.sum_congr rfl
    intro i _
    ring

theorem seed_wind (hd : 0 < d) (t : ℝ) {A : Finset ℂ} (ha : A ⊆ sites d) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ S e, 0 < e → e < δ →
      HasWinding ((seed d t A).field S e 0) (A.card : ℤ) := by
  have per (e : ℝ) : Function.Periodic (fun x => rot x ^ d - 1 + e * patch d A x) lap := by
    intro x
    simp only [patch,rot_period x]
  obtain ⟨δ,hδ,h⟩ := compare_grid hd ha (fun p => patch d A p.2)
    (by unfold patch rot; fun_prop) per (by
      intro x hx
      simp [patch_site hd A x hx])
  refine ⟨min δ 1,lt_min hδ zero_lt_one,?_⟩
  intro S e he hl
  have hs := h (e^2) (by positivity) (by nlinarith [(lt_min_iff.mp hl).1,(lt_min_iff.mp hl).2])
  rw [funext (seed_start t A S e)]
  simpa using hs.shift (-(d*t))

theorem seed_final (t : ℝ) (A S : Finset ℂ) (e x : ℝ) :
    (seed d t A).field S e t x =
      rot x ^ d - 1 + (e:ℂ)*((e:ℂ)*tail d t A (kernel t x)) := by
  unfold Packet.field
  rw [seed_act]
  have h : rot ((d:ℝ)^2*t) * phase t d = 1 := by
    unfold phase
    rw [← rot_add]
    push_cast
    rw [neg_mul,add_neg_cancel,rot_zero]
  have h0 : kernel t x 0 = 1 := by simp [kernel,phase,tone,rot_zero]
  unfold baseTest
  rw [h0,show kernel t x d = phase t d * tone x d from rfl,← mul_assoc,h,tone_nat]
  ring

/-- Invariant during construction. D lists the sites already assigned a sign.
The response identity at e = 0 is part of an exact continuous expansion. -/
structure Ready (P : Packet) (t : ℝ) (d : ℕ) (A D : Finset ℂ) : Prop where
  base : ∀ S φ, P.act S 0 φ = baseTest t d φ
  bright : ∀ S e x, ‖P.field S e 0 x‖ = ‖P.field ∅ e 0 x‖
  starts : ∃ δ : ℝ, 0 < δ ∧ ∀ S e, 0 < e → e < δ →
      HasWinding (P.field S e 0) (A.card : ℤ)
  response : ∀ S, ∃ R : ℝ × ℝ → ℂ, Continuous R ∧
    (∀ e x, P.field S e t x = rot x ^ d - 1 + e * R (e,x)) ∧
    ∀ x, rot x ∈ sites d →
      (R (0,x)).re = if rot x ∈ D then sign S (rot x) * d else 0

theorem seed_ready (hd : 0 < d) (t : ℝ) {A : Finset ℂ} (ha : A ⊆ sites d) :
    Ready (seed d t A) t d A ∅ := by
  constructor
  · intro S φ
    simp [seed_act]
  · intro S e x
    simp only [seed_start]
  · exact seed_wind hd t ha
  · intro S
    refine ⟨fun p => (p.1:ℂ)*tail d t A (kernel t p.2),?_,seed_final t A S,?_⟩
    · unfold tail kernel tone rot
      fun_prop
    · simp

theorem next_ready {P : Packet} {A D : Finset ℂ} {t : ℝ} (h : Ready P t d A D)
    (a : ℂ) (ha : a ∉ D) (b : Block d)
    (hb : ∀ x, rot x ∈ sites d → (I * effect b t x).re = if a = rot x then (d:ℝ) else 0) :
    Ready (extend P a b) t d A (insert a D) := by
  constructor
  · intro S φ
    simp [extend_act,h.base]
  · intro S e x
    rw [extend_launch,extend_launch,norm_mul,norm_mul,ripple_norm,h.bright]
  · obtain ⟨δ,hδ,hs⟩ := h.starts
    exact ⟨δ,hδ,fun S e he hl => extend_winding _ _ _ _ _ (hs S e he hl)⟩
  · intro S
    obtain ⟨R,hc,hr,hs⟩ := h.response S
    refine ⟨fun p => R p + (sign S a : ℂ) * (I * side P b S p.1 (kernel t p.2)),
      hc.add (continuous_const.mul (continuous_const.mul (side_cont P b S t))),?_,?_⟩
    · intro e x
      change (extend P a b).act S e (kernel t x) = _
      rw [extend_act]
      unfold Packet.field at hr
      rw [hr]
      ring
    · intro x hx
      have e0 : side P b S 0 (kernel t x) = effect b t x := by
        simp only [side,h.base,effect,paired]
      simp only [Complex.add_re,Complex.re_ofReal_mul,hs _ hx,e0,hb _ hx]
      by_cases e : a = rot x
      · subst a; simp [ha]
      · simp [e,Ne.symm e]

/-- A new pair of carrier bands clears every previous frequency and any
requested separation L. Tags must agree locally before multiplication. -/
theorem construct (hd : 0 < d) {t : ℝ} (hg : ¬returns t (d^3))
    {A : Finset ℂ} (ha : A ⊆ sites d) (D : Finset ℂ) (hs : D ⊆ sites d) (L : ℕ) :
    ∃ P : Packet, P.localTags L ∧ Ready P t d A D := by
  induction D using Finset.induction_on generalizing L with
  | empty => exact ⟨seed d t A,fun _ _ _ => rfl,seed_ready hd t ha⟩
  | @insert a D hn ih =>
    obtain ⟨P,ht,hp⟩ := ih (fun _ h => hs (Finset.mem_insert_of_mem h)) (L+2*d)
    obtain ⟨K,hK⟩ := P.bounded
    let B := 2*K+L+1
    obtain ⟨b,hb,hr⟩ := program hd hg (hs (Finset.mem_insert_self a D)) B
    have hM : 2*K+L < B*d := lt_of_lt_of_le (Nat.lt_succ_self _) (Nat.le_mul_of_pos_right B hd)
    exact ⟨extend P a b,extend_tags P a b K L (B*d) hK hM hb ht,next_ready hp a hn b hr⟩

theorem final_count {P : Packet} {A : Finset ℂ} {t : ℝ}
    (hd : 0 < d) (h : Ready P t d A (sites d)) (S : Finset ℂ) (hs : S ⊆ sites d) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ e : ℝ, 0 < e → e < δ → HasWinding (P.field S e t) (S.card:ℤ) := by
  obtain ⟨R,hc,hr,hs'⟩ := h.response S
  have eq (e : ℝ) : P.field S e t = fun x => rot x ^ d - 1 + e * R (e,x) := funext (hr e)
  simp_rw [eq]
  exact compare_grid hd hs R hc (fun e => by rw [← eq];exact field_per _ _ _ _)
    (fun x hx => by rw [hs' x hx,if_pos hx])

/-- One epsilon works for all subsets of the finite grid. -/
theorem common_e {P : Packet} {A : Finset ℂ} {t : ℝ}
    (hd : 0 < d) (h : Ready P t d A (sites d)) :
    ∃ e : ℝ, 0 < e ∧ ∀ S ⊆ sites d, HasWinding (P.field S e 0) (A.card:ℤ) ∧
      HasWinding (P.field S e t) (S.card:ℤ) := by
  obtain ⟨δ,hδ,hstart⟩ := h.starts
  let F := (sites d).powerset
  have each (s : ↥F) : ∃ a : ℝ, 0 < a ∧ ∀ e : ℝ, 0 < e → e < a →
      HasWinding (P.field s.val e t) (s.val.card:ℤ) :=
    final_count hd h _ (Finset.mem_powerset.mp s.property)
  choose a ha using each
  haveI : Nonempty ↥F := ⟨⟨∅,by simp [F]⟩⟩
  obtain ⟨s,_,hmin⟩ := Finset.exists_min_image Finset.univ a Finset.univ_nonempty
  let e := min δ (a s) / 2
  have hpos : 0 < e := half_pos (lt_min hδ (ha s).1)
  have hlt : e < min δ (a s) := half_lt_self (lt_min hδ (ha s).1)
  refine ⟨e,hpos,?_⟩
  intro S hS
  let u : ↥F := ⟨S,Finset.mem_powerset.mpr hS⟩
  exact ⟨hstart S e hpos (lt_min_iff.mp hlt).1,
    (ha u).2 e hpos ((lt_min_iff.mp hlt).2.trans_le (hmin u (Finset.mem_univ u)))⟩

#print axioms patch_site
#print axioms seed_act
#print axioms seed_start
#print axioms seed_wind
#print axioms seed_final
#print axioms seed_ready
#print axioms next_ready
#print axioms construct
#print axioms final_count
#print axioms common_e
end Shared
end
