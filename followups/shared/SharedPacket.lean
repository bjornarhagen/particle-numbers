import SharedClock

noncomputable section
open Real Study677
open Complex (I)
open scoped Classical ComplexConjugate Topology
namespace Shared

/-- Terms, before combining duplicate signed frequencies.
Only tags depend on the sign selection S. -/
structure Packet where
  Idx : Type
  fin : Fintype Idx
  k : Idx → ℤ
  amp : Idx → ℝ → ℂ
  tag : Idx → Finset ℂ → ℝ
  ct : ∀ i, Continuous (amp i)
  sq : ∀ i S, tag i S * tag i S = 1

attribute [instance] Packet.fin

def Packet.act (P : Packet) (S : Finset ℂ) (e : ℝ) (φ : ℤ → ℂ) :=
  ∑ i, P.amp i e * P.tag i S * φ (P.k i)
def Packet.field (P : Packet) (S : Finset ℂ) (e t x : ℝ) :=
  P.act S e (kernel t x)

def Packet.localTags (P : Packet) (L : ℕ) :=
  ∀ i j, |P.k i - P.k j| ≤ (L:ℤ) → P.tag i = P.tag j

theorem Packet.bounded (P : Packet) : ∃ K : ℕ, ∀ i, (P.k i).natAbs ≤ K := by
  obtain ⟨K,hK⟩ := (Set.finite_range (fun i => (P.k i).natAbs)).bddAbove
  exact ⟨K,fun i => hK (Set.mem_range_self i)⟩

variable {d : ℕ}

def stepK (b : Block d) : Option (Fin d × Bool) → ℤ
  | none => 0
  | some (i,true) => b.m i
  | some (i,false) => -(b.m i : ℤ)

def stepA (b : Block d) (e : ℝ) : Option (Fin d × Bool) → ℂ
  | none => 1
  | some (i,true) => e * I * b.c i
  | some (i,false) => e * I * conj (b.c i)

def stepS (a : ℂ) (S : Finset ℂ) : Option (Fin d × Bool) → ℝ
  | none => 1
  | some _ => sign S a

def extend (P : Packet) (a : ℂ) (b : Block d) : Packet where
  Idx := Option (Fin d × Bool) × P.Idx
  fin := inferInstance
  k i := P.k i.2 + stepK b i.1
  amp i e := stepA b e i.1 * P.amp i.2 e
  tag i S := stepS a S i.1 * P.tag i.2 S
  ct := by
    rintro ⟨_|⟨i,v⟩,j⟩
    · simpa [stepA] using P.ct j
    · cases v <;> simp only [stepA] <;> exact Continuous.mul (by fun_prop) (P.ct j)
  sq := by
    rintro ⟨_|⟨i,v⟩,j⟩ S
    · simp [stepS,P.sq]
    · simp only [stepS]
      rw [mul_mul_mul_comm,sign_sq,P.sq,one_mul]

theorem extend_tags (P : Packet) (a : ℂ) (b : Block d) (K L M : ℕ)
    (hk : ∀ i, (P.k i).natAbs ≤ K) (hm : 2*K+L < M)
    (hb : ∀ r, M ≤ b.m r ∧ b.m r ≤ M + 2*d) (hp : P.localTags (L+2*d)) :
    (extend P a b).localTags L := by
  rintro ⟨u,i⟩ ⟨v,j⟩ h
  change |P.k i + stepK b u - (P.k j + stepK b v)| ≤ (L:ℤ) at h
  rw [abs_le] at h
  have hi := hk i
  have hj := hk j
  have small : |P.k i - P.k j| ≤ ((L+2*d:ℕ):ℤ) := by
    rw [abs_le]
    rcases u with _|⟨p,_|_⟩ <;> rcases v with _|⟨q,_|_⟩ <;> simp only [stepK] at h
    all_goals try have h1 := hb p
    all_goals try have h2 := hb q
    all_goals omega
  funext S
  change stepS a S u * P.tag i S = stepS a S v * P.tag j S
  rw [hp i j small]
  rcases u with _|⟨p,_|_⟩ <;> rcases v with _|⟨q,_|_⟩ <;> try rfl
  all_goals simp only [stepK] at h
  all_goals try have h1 := hb p
  all_goals try have h2 := hb q
  all_goals omega

def side (P : Packet) (b : Block d) (S : Finset ℂ) (e : ℝ) (φ : ℤ → ℂ) :=
  ∑ i, (b.c i * P.act S e (fun k => φ (k+b.m i)) +
    conj (b.c i) * P.act S e (fun k => φ (k+ -(b.m i:ℤ))))

theorem extend_act (P : Packet) (a : ℂ) (b : Block d) (S : Finset ℂ) (e : ℝ) (φ : ℤ → ℂ) :
    (extend P a b).act S e φ = P.act S e φ + e * (sign S a:ℂ) * I * side P b S e φ := by
  unfold Packet.act side
  change (∑ i : Option (Fin d × Bool) × P.Idx,
    stepA b e i.1 * P.amp i.2 e * ↑(stepS a S i.1 * P.tag i.2 S) *
    φ (P.k i.2 + stepK b i.1)) = _
  rw [Fintype.sum_prod_type,Fintype.sum_option,Fintype.sum_prod_type,Finset.mul_sum]
  simp only [Fintype.sum_bool,stepA,stepK,stepS,one_mul,add_zero]
  congr 1
  apply Finset.sum_congr rfl
  intro i _
  simp only [Packet.act, mul_add,Finset.mul_sum,Complex.ofReal_mul]
  congr 1 <;> apply Finset.sum_congr rfl <;> intro j _ <;> ring

def Packet.coeff (P : Packet) (S : Finset ℂ) (e : ℝ) (k : ℤ) : ℂ :=
  ∑ i, if P.k i = k then P.amp i e * P.tag i S else 0

theorem coeff_fixed (P : Packet) (ht : P.localTags 0) (S : Finset ℂ) (e : ℝ) (k : ℤ) :
    ‖P.coeff S e k‖ = ‖P.coeff ∅ e k‖ := by
  by_cases h : ∃ i, P.k i = k
  · obtain ⟨i,hi⟩ := h
    let C := ∑ j, if P.k j = k then P.amp j e else 0
    have eq (T : Finset ℂ) : ‖P.coeff T e k‖ = ‖C‖ := by
      have ec : P.coeff T e k = C * P.tag i T := by
        unfold Packet.coeff C
        rw [Finset.sum_mul]
        apply Finset.sum_congr rfl
        intro j _
        by_cases hj : P.k j = k
        · simp [hj,ht j i (by simp [hj,hi])]
        · simp [hj]
      have hu : |P.tag i T| = 1 := by
        nlinarith [P.sq i T,sq_abs (P.tag i T),abs_nonneg (P.tag i T)]
      rw [ec,norm_mul,Complex.norm_real,Real.norm_eq_abs,hu,mul_one]
    rw [eq,eq]
  · push Not at h
    simp [Packet.coeff,h]

theorem field_eq (P : Packet) (K : ℕ) (hk : ∀ i, (P.k i).natAbs ≤ K)
    (S : Finset ℂ) (e t : ℝ) : wave (band K) (P.coeff S e) t = P.field S e t := by
  funext x
  simp only [wave,Packet.coeff,Finset.sum_mul,ite_mul,zero_mul]
  rw [Finset.sum_comm]
  unfold Packet.field Packet.act
  apply Finset.sum_congr rfl
  intro i _
  have hi : P.k i ∈ band K := by
    rw [band,Finset.mem_Icc]
    have := hk i
    omega
  rw [Finset.sum_ite_eq,if_pos hi]
  unfold kernel phase tone rot
  push_cast
  ring

theorem outside (P : Packet) (K : ℕ) (hk : ∀ i, (P.k i).natAbs ≤ K)
    (S : Finset ℂ) (e : ℝ) (k : ℤ) (hn : k ∉ band K) : P.coeff S e k = 0 := by
  have h (i : P.Idx) : P.k i ≠ k := by
    intro h
    apply hn
    rw [band,Finset.mem_Icc]
    have := hk i
    omega
  simp [Packet.coeff,h]

def shift (P : Packet) (w : ℤ) : Packet := { P with k := fun i => P.k i + w }

theorem shift_tags (P : Packet) (w : ℤ) (h : P.localTags 0) : (shift P w).localTags 0 := by
  intro i j h'
  exact h i j (by simpa [shift] using h')

theorem kernel_move (k w : ℤ) (t x : ℝ) :
    kernel t x (k+w) = kernel t x w * kernel t (x-2*w*t) k := by
  unfold kernel phase tone
  simp only [← rot_add,Int.cast_add]
  ring_nf

theorem field_shift (P : Packet) (w : ℤ) (S : Finset ℂ) (e t x : ℝ) :
    (shift P w).field S e t x = kernel t x w * P.field S e t (x-2*w*t) := by
  simp only [Packet.field,Packet.act,shift,Finset.mul_sum,kernel_move]
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem shift_winding (P : Packet) (w : ℤ) (S : Finset ℂ) (e t : ℝ)
    {n : ℤ} (h : HasWinding (P.field S e t) n) :
    HasWinding ((shift P w).field S e t) (w+n) := by
  have hk : HasWinding (fun x => kernel t x w) w := by
    have ha : phase t w ≠ 0 := Complex.exp_ne_zero _
    simpa [kernel,tone,rot] using (const_winding ha).mul (mode_winding w)
  simpa only [funext (field_shift P w S e t)] using hk.mul (h.shift (2*w*t))

theorem shift_brightness (P : Packet) (w : ℤ) (S : Finset ℂ) (e x : ℝ) :
    ‖(shift P w).field S e 0 x‖ = ‖P.field S e 0 x‖ := by
  simp [field_shift,kern_zero,tone,norm_rot]

def ripple (b : Block d) (x : ℝ) : ℝ := ∑ i, 2 * (b.c i * tone x (b.m i)).re

theorem ramp_period (b : Block d) : Function.Periodic (ripple b) lap := by
  intro x
  have hh (k : ℤ) : tone (x+lap) k = tone x k := by simpa only [kern_zero] using kern_per 0 k x
  simp only [ripple,hh]

theorem side_launch (P : Packet) (b : Block d) (S : Finset ℂ) (e x : ℝ) :
    side P b S e (kernel 0 x) = P.field S e 0 x * ripple b x := by
  have ha (k : ℤ) : P.act S e (fun l => kernel 0 x (l+k)) = P.field S e 0 x * tone x k := by
    simp only [Packet.field,Packet.act,kern_zero,tone_add,Finset.sum_mul,mul_assoc]
  unfold side ripple
  rw [Complex.ofReal_sum,Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  have neg : tone x (-(b.m i:ℤ)) = conj (tone x (b.m i)) := by
    simp only [tone,Int.cast_neg,neg_mul,rot_minus]
  rw [ha,ha,neg,← Complex.add_conj,map_mul]
  ring

def rippleFactor (a : ℂ) (b : Block d) (S : Finset ℂ) (e x : ℝ) :=
  1 + (e:ℂ) * sign S a * I * ripple b x

theorem ripple_wind (a : ℂ) (b : Block d) (S : Finset ℂ) (e : ℝ) :
    HasWinding (rippleFactor a b S e) 0 := by
  let H (p : ℝ × ℝ) := rippleFactor a b S (p.1 * e) p.2
  have hp (u : ℝ) : Function.Periodic (fun x => H (u,x)) lap := by
    intro x
    simp only [H,rippleFactor,ramp_period b x]
  have hn (p : ℝ × ℝ) : H p ≠ 0 := by
    intro h
    simpa [H,rippleFactor] using congrArg Complex.re h
  have h0 : HasWinding (fun x => H (0,x)) 0 := by
    simpa [H,rippleFactor] using const_winding (one_ne_zero : (1:ℂ) ≠ 0)
  simpa [H] using winding_path H (by unfold H rippleFactor ripple tone rot;fun_prop)
    hp hn 0 1 0 h0

theorem ripple_norm (a : ℂ) (b : Block d) (S : Finset ℂ) (e x : ℝ) :
    ‖rippleFactor a b S e x‖ = ‖rippleFactor a b ∅ e x‖ := by
  apply (pow_left_inj₀ (norm_nonneg _) (norm_nonneg _) (by norm_num : 2 ≠ (0:ℕ))).mp
  simp [Complex.sq_norm,Complex.normSq_apply,rippleFactor,sign]
  split <;> ring

theorem extend_launch (P : Packet) (a : ℂ) (b : Block d) (S : Finset ℂ) (e x : ℝ) :
    (extend P a b).field S e 0 x = P.field S e 0 x * rippleFactor a b S e x := by
  change (extend P a b).act _ _ _ = _
  rw [extend_act,side_launch]
  unfold rippleFactor Packet.field
  ring

theorem extend_winding (P : Packet) (a : ℂ) (b : Block d) (S : Finset ℂ) (e : ℝ)
    {n : ℤ} (h : HasWinding (P.field S e 0) n) :
    HasWinding ((extend P a b).field S e 0) n := by
  rw [funext (extend_launch P a b S e)]
  simpa only [add_zero] using h.mul (ripple_wind a b S e)

theorem side_cont (P : Packet) (b : Block d) (S : Finset ℂ) (t : ℝ) :
    Continuous (fun p : ℝ × ℝ => side P b S p.1 (kernel t p.2)) := by
  have h (i : P.Idx) : Continuous (fun p : ℝ × ℝ => P.amp i p.1) :=
    (P.ct i).comp continuous_fst
  unfold side Packet.act kernel tone rot
  fun_prop

theorem field_per (P : Packet) (S : Finset ℂ) (e t : ℝ) :
    Function.Periodic (P.field S e t) lap := by
  intro x
  simp only [Packet.field,Packet.act]
  apply Finset.sum_congr rfl
  intro i _
  rw [show kernel t (x+lap) (P.k i) = kernel t x (P.k i) from kern_per t (P.k i) x]


#print axioms Packet.bounded
#print axioms extend_tags
#print axioms extend_act
#print axioms coeff_fixed
#print axioms field_eq
#print axioms outside
#print axioms shift_tags
#print axioms kernel_move
#print axioms field_shift
#print axioms shift_winding
#print axioms shift_brightness
#print axioms ramp_period
#print axioms side_launch
#print axioms ripple_wind
#print axioms ripple_norm
#print axioms extend_launch
#print axioms extend_winding
#print axioms side_cont
#print axioms field_per
end Shared
end
