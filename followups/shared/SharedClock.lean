import SharedGrid

noncomputable section
open Real Study677
open Complex (I)
open scoped Classical ComplexConjugate Topology
namespace Shared

/-- A multiple of the time is an integral number of half periods. -/
def returns (t : ℝ) (k : ℕ) : Prop := ∃ b : ℤ, (k:ℝ)*t = b * π

theorem combine {t : ℝ} {m n d : ℕ} (hm : returns t m) (hn : returns t n)
    (u v : ℤ) (he : (d:ℤ) = u * m + v * n) : returns t d := by
  obtain ⟨a,ha⟩ := hm
  obtain ⟨b,hb⟩ := hn
  have h : (d:ℝ) = (u:ℝ)*m + (v:ℝ)*n := by exact_mod_cast he
  refine ⟨u*a+v*b,?_⟩
  rw [h,add_mul,mul_assoc,mul_assoc (v:ℝ),ha,hb]
  push_cast
  ring

theorem grid_size {t : ℝ} (ht : ∀ m : ℤ, t ≠ m * π) (N : ℕ) :
    ∃ d : ℕ, 0 < d ∧ 2*N ≤ d ∧ ¬returns t (d^3) := by
  let k := 2*N+1
  by_cases h : returns t (k^3)
  · refine ⟨k+1,by omega,by omega,?_⟩
    intro h'
    have h1 : returns t 1 := combine h' h
      (1-3*(k:ℤ)+6*(k:ℤ)^2) (-(10+15*(k:ℤ)+6*(k:ℤ)^2)) (by push_cast; ring)
    obtain ⟨b,hb⟩ := h1
    exact ht b (by simpa using hb)
  · exact ⟨k,by omega,by omega,h⟩

def works (t : ℝ) (d m : ℕ) : Prop :=
  ¬ returns t (m^2) ∧ ¬ returns t (m*d)

theorem two_choices {t : ℝ} {d : ℕ} (hg : ¬ returns t (d^3)) (m : ℕ) :
    works t d m ∨ works t d (m+d) := by
  by_contra bad
  unfold works at bad
  push Not at bad
  have h1 : returns t (m^2) ∨ returns t (m*d) := or_iff_not_imp_left.mpr bad.1
  have h2 : returns t ((m+d)^2) ∨ returns t ((m+d)*d) := or_iff_not_imp_left.mpr bad.2
  apply hg
  rcases h1 with h|h <;> rcases h2 with h'|h'
  · exact combine h h' (2*(m:ℤ)+3*d) ((d:ℤ)-2*m) (by push_cast; ring)
  · exact combine h h' d ((d:ℤ)-m) (by push_cast; ring)
  · exact combine h h' (-(m:ℤ)-2*d) d (by push_cast; ring)
  · exact combine h h' (-(d:ℤ)) d (by push_cast; ring)

def phase (t : ℝ) (k : ℤ) := rot (-((k:ℝ)^2)*t)
def tone (x : ℝ) (k : ℤ) := rot (k*x)
def kernel (t x : ℝ) (k : ℤ) := phase t k * tone x k
def crossPhase (t : ℝ) (d : ℕ) (k : ℤ) := rot (-2*k*d*t)
def baseTest (t : ℝ) (d : ℕ) (φ : ℤ → ℂ) := rot ((d:ℝ)^2*t)*φ d - φ 0

theorem tone_nat (x : ℝ) (k : ℕ) : tone x k = rot x ^ k := by
  unfold tone rot
  rw [← Complex.exp_nat_mul]
  push_cast
  ring_nf

theorem rot_zero : rot 0 = 1 := by simp [rot]
theorem rot_minus (x : ℝ) : rot (-x) = conj (rot x) := by
  simp [rot_formula,-Complex.ofReal_cos,-Complex.ofReal_sin]

theorem tone_add (x : ℝ) (k l : ℤ) : tone x (k+l) = tone x k * tone x l := by
  rw [tone,Int.cast_add,add_mul,rot_add]
  rfl

theorem kern_zero (x : ℝ) (k : ℤ) : kernel 0 x k = tone x k := by
  simp [kernel,phase,rot_zero]

theorem kern_per (t : ℝ) (k : ℤ) : Function.Periodic (fun x => kernel t x k) lap := by
  intro x
  have hp := (rot_period.int_mul k) ((k:ℝ)*x)
  simp only [kernel,tone,mul_add (k:ℝ) x lap,hp]

theorem shifted_base {d : ℕ} (t x : ℝ) (hs : rot x ^ d = 1) (k : ℤ) :
    baseTest t d (fun l => kernel t x (l+k)) =
      phase t k * ((crossPhase t d k - 1) * tone x k) := by
  have hw : rot ((d:ℝ)^2*t) * phase t (d+k) = phase t k * crossPhase t d k := by
    unfold phase crossPhase
    rw [← rot_add,← rot_add]
    push_cast
    ring_nf
  simp only [baseTest,kernel]
  rw [tone_add,tone_nat,hs,one_mul,← mul_assoc,hw,zero_add]
  ring

theorem usable {d m : ℕ} {t : ℝ} (h : works t d m) :
    (phase t m).im ≠ 0 ∧ crossPhase t d m - 1 ≠ 0 := by
  constructor
  · intro he
    unfold phase rot at he
    rw [Complex.exp_ofReal_mul_I_im,Real.sin_eq_zero_iff] at he
    obtain ⟨b,hb⟩ := he
    apply h.1
    refine ⟨-b,?_⟩
    push_cast at hb ⊢
    linarith
  · intro he
    have hc := congrArg Complex.re (sub_eq_zero.mp he)
    unfold crossPhase rot at hc
    rw [Complex.exp_ofReal_mul_I_re,Complex.one_re,Real.cos_eq_one_iff] at hc
    obtain ⟨b,hb⟩ := hc
    apply h.2
    refine ⟨-b,?_⟩
    push_cast at hb ⊢
    linarith

def gain (t : ℝ) (d m : ℕ) : ℂ :=
  ↑(-2 * (phase t m).im : ℝ) * (crossPhase t d m - 1)

def paired (d : ℕ) (t x : ℝ) (c : ℂ) (m : ℕ) :=
  c * baseTest t d (fun l => kernel t x (l+m)) +
  conj c * baseTest t d (fun l => kernel t x (l+ -(m:ℤ)))

theorem response {d : ℕ} (t x : ℝ) (hs : rot x ^ d = 1) (c : ℂ) (m : ℕ) :
    (I * paired d t x c m).re = (gain t d m * c * tone x m).re := by
  have e1 : phase t (-(m:ℤ)) = phase t m := by simp [phase]
  have e2 : tone x (-(m:ℤ)) = conj (tone x m) := by
    simp only [tone,Int.cast_neg,neg_mul,rot_minus]
  have e3 : crossPhase t d (-(m:ℤ)) = conj (crossPhase t d m) := by
    unfold crossPhase
    rw [← rot_minus,Int.cast_neg]
    ring_nf
  unfold paired gain
  rw [shifted_base t x hs,shifted_base t x hs,e1,e2,e3]
  simp [Complex.mul_re,Complex.mul_im]
  ring

/-- Interpolation by a geometric sum on the grid. -/
theorem delta_sum {d : ℕ} (hd : 0 < d) {a z : ℂ}
    (ha : a ∈ sites d) (hz : z ∈ sites d) :
    (∑ r : Fin d, (a⁻¹)^r.val * z^r.val) = if a = z then (d:ℂ) else 0 := by
  have na : a ≠ 0 := norm_pos_iff.mp (by rw [site_unit hd ha];norm_num)
  simp_rw [← mul_pow]
  rw [Fin.sum_univ_eq_sum_range (fun n => (a⁻¹*z)^n)]
  split
  · rename_i h; subst z; simp [na]
  · rename_i h
    have hn : a⁻¹*z - 1 ≠ 0 := sub_ne_zero.mpr (by
      intro e
      have g := congrArg (fun y => a * y) e
      simp [na] at g
      exact h g.symm)
    apply mul_right_cancel₀ hn
    rw [geom_sum_mul, mul_pow,inv_pow,(site hd a).mp ha,(site hd z).mp hz]
    norm_num

/-- One programmable factor per site. The carrier block can be arbitrarily far out. -/
structure Block (d : ℕ) where
  m : Fin d → ℕ
  c : Fin d → ℂ

def effect {d : ℕ} (b : Block d) (t x : ℝ) :=
  ∑ i, paired d t x (b.c i) (b.m i)

theorem program {t : ℝ} {d : ℕ} (hd : 0 < d) (hg : ¬returns t (d^3))
    {a : ℂ} (ha : a ∈ sites d) (B : ℕ) :
    ∃ b : Block d, (∀ r, B*d ≤ b.m r ∧ b.m r ≤ B*d+2*d) ∧
      ∀ x, rot x ∈ sites d → (I * effect b t x).re = if a = rot x then (d:ℝ) else 0 := by
  have sel (i : Fin d) : ∃ m : ℕ, works t d m ∧ B*d ≤ m ∧ m ≤ B*d+2*d ∧
      ∀ z ∈ sites d, z^m = z^i.val := by
    rcases two_choices hg (B*d+i.val) with h|h
    · refine ⟨_,h,by omega,by omega,?_⟩
      intro z hz
      rw [pow_add,mul_comm B d,pow_mul,(site hd _).mp hz,one_pow,one_mul]
    · refine ⟨_,h,by omega,by omega,?_⟩
      intro z hz
      rw [pow_add,pow_add,mul_comm B d,pow_mul,(site hd _).mp hz,one_pow,one_mul,mul_one]
  choose m hm using sel
  let b : Block d := ⟨m,fun i => (gain t d (m i))⁻¹ * (a⁻¹)^i.val⟩
  refine ⟨b,fun i => ⟨(hm i).2.1,(hm i).2.2.1⟩,?_⟩
  intro x hx
  have eq (i : Fin d) :
      (I * paired d t x (b.c i) (b.m i)).re = ((a⁻¹)^i.val * rot x^i.val).re := by
    have u := usable (hm i).1
    have ng : gain t d (m i) ≠ 0 :=
      mul_ne_zero (Complex.ofReal_ne_zero.mpr (mul_ne_zero (by norm_num) u.1)) u.2
    rw [response _ _ ((site hd _).mp hx),tone_nat]
    simp only [b,← mul_assoc,mul_inv_cancel₀ ng,one_mul,(hm i).2.2.2 _ hx]
  unfold effect
  rw [Finset.mul_sum,Complex.re_sum]
  simp_rw [eq]
  rw [← Complex.re_sum,delta_sum hd ha hx]
  split <;> simp

#print axioms combine
#print axioms grid_size
#print axioms two_choices
#print axioms tone_nat
#print axioms rot_zero
#print axioms rot_minus
#print axioms tone_add
#print axioms kern_zero
#print axioms kern_per
#print axioms shifted_base
#print axioms usable
#print axioms response
#print axioms delta_sum
#print axioms program
end Shared
end
