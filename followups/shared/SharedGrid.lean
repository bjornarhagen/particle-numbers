import Statement677

noncomputable section
open Real Study677
open Complex (I)
open scoped Classical ComplexConjugate Topology
namespace Shared

open Polynomial

def sites (d : ℕ) := nthRootsFinset d (1:ℂ)

theorem site {d : ℕ} (hd : 0 < d) (z : ℂ) : z ∈ sites d ↔ z^d = 1 :=
  mem_nthRootsFinset hd 1

theorem site_unit {d : ℕ} (hd : 0 < d) {z : ℂ} (hz : z ∈ sites d) : ‖z‖ = 1 := by
  apply (pow_left_inj₀ (norm_nonneg z) zero_le_one hd.ne').mp
  rw [← norm_pow,(site hd z).mp hz,norm_one,one_pow]

theorem nodup_sites {d : ℕ} (hd : 0 < d) : (nthRoots d (1:ℂ)).Nodup :=
  nodup_roots (separable_X_pow_sub_C 1 (by exact_mod_cast hd.ne') one_ne_zero)

theorem size_sites {d : ℕ} (hd : 0 < d) : (sites d).card = d := by
  rw [sites,nthRootsFinset_def,Multiset.toFinset_card_of_nodup (nodup_sites hd),nthRoots,
    ← (IsAlgClosed.splits _).natDegree_eq_card_roots,natDegree_X_pow_sub_C]

theorem grid_poly {d : ℕ} (hd : 0 < d) :
    (∏ a ∈ sites d, (X - C a)) = X^d - C (1:ℂ) := by
  rw [sites,nthRootsFinset_def,← Multiset.toFinset_eq (nodup_sites hd),Finset.prod_eq_multiset_prod]
  exact ((IsAlgClosed.splits _).eq_prod_roots_of_monic (monic_X_pow_sub_C 1 hd.ne')).symm

theorem grid_eval {d : ℕ} (hd : 0 < d) (z : ℂ) :
    (∏ a ∈ sites d, (z-a)) = z^d - 1 := by
  simpa [map_prod] using congrArg (evalRingHom z) (grid_poly hd)

theorem grid_der {d : ℕ} (hd : 0 < d) {a : ℂ} (ha : a ∈ sites d) :
    a * (∏ b ∈ (sites d).erase a, (a-b)) = d := by
  have h := grid_poly hd
  rw [← Finset.mul_prod_erase _ _ ha] at h
  have e := congrArg (evalRingHom a) (congrArg derivative h)
  simp only [derivative_mul,derivative_one,derivative_X,derivative_C,derivative_X_pow,
    map_add,map_sub,map_mul,map_one,map_prod,map_pow,coe_evalRingHom,eval_X,eval_C,
    sub_self,zero_mul,sub_zero,one_mul,add_zero] at e
  rw [e]
  calc
    _ = (d:ℂ) * (a^(d-1)*a) := by ring
    _ = d := by rw [← pow_succ,Nat.sub_add_cancel hd,(site hd a).mp ha,mul_one]

def sign (S : Finset ℂ) (a : ℂ) : ℝ := if a ∈ S then 1 else -1

theorem sign_sq (S : Finset ℂ) (a : ℂ) : sign S a * sign S a = 1 := by
  unfold sign
  split <;> norm_num

def radial (S : Finset ℂ) (e : ℝ) (a : ℂ) : ℂ := (1-(e:ℂ)*sign S a)*a
def model (D S : Finset ℂ) (e : ℝ) (z : ℂ) : ℂ := ∏ a ∈ D, (z - radial S e a)

theorem model_expansion (D S : Finset ℂ) :
    ∃ R : ℝ × ℂ → ℂ, Continuous R ∧ ∀ e z,
      model D S e z = (∏ a ∈ D, (z-a)) + (e:ℂ)*R (e,z) := by
  induction D using Finset.induction_on with
  | empty => exact ⟨fun _ => 0,continuous_const,by simp [model]⟩
  | @insert a D ha ih =>
    obtain ⟨R,hR,hr⟩ := ih
    refine ⟨fun p => (p.2-radial S p.1 a)*R p + sign S a*a*(∏ b ∈ D,(p.2-b)),
      by unfold radial; fun_prop, ?_⟩
    intro e z
    have h : model (insert a D) S e z = (z-radial S e a)*model D S e z :=
      Finset.prod_insert ha
    rw [h,hr,Finset.prod_insert ha]
    unfold radial
    ring

theorem model_data {d : ℕ} (hd : 0 < d) (S : Finset ℂ) :
    ∃ R : ℝ × ℂ → ℂ, Continuous R ∧
    (∀ e z, model (sites d) S e z = z^d-1+(e:ℂ)*R (e,z)) ∧
    (∀ a ∈ sites d, R (0,a) = (sign S a:ℂ)*d) := by
  obtain ⟨R,hR,hr⟩ := model_expansion (sites d) S
  simp_rw [grid_eval hd] at hr
  refine ⟨R,hR,hr,?_⟩
  intro a ha
  have h : (fun e : ℝ => R (e,a)) =
      fun e => (sign S a:ℂ)*a*model ((sites d).erase a) S e a := by
    refine Continuous.ext_on (dense_compl_singleton 0) (by fun_prop)
      (by unfold model radial; fun_prop) ?_
    intro e he
    have hne : e ≠ (0:ℝ) := he
    apply mul_left_cancel₀ (Complex.ofReal_ne_zero.mpr hne)
    have hv := hr e a
    rw [(site hd a).mp ha,sub_self,zero_add] at hv
    change (e:ℂ)*R (e,a) = (e:ℂ)*((sign S a:ℂ)*a*model ((sites d).erase a) S e a)
    rw [← hv]
    unfold model
    rw [← Finset.mul_prod_erase (sites d) _ ha]
    unfold radial
    ring
  have h0 := congrFun h 0
  simpa [model,radial,mul_assoc,grid_der hd ha] using h0

theorem model_winding {D S : Finset ℂ} {e : ℝ} (he : 0 < e) (hl : e < 1)
    (hu : ∀ a ∈ D, ‖a‖ = 1) :
    HasWinding (fun x => model D S e (rot x)) ((D ∩ S).card:ℤ) := by
  induction D using Finset.induction_on with
  | empty => simpa [model] using const_winding (one_ne_zero : (1:ℂ) ≠ 0)
  | @insert a D ha ih =>
    have hn := hu a (Finset.mem_insert_self _ _)
    have hr : ‖radial S e a‖ = 1 - e * sign S a := by
      unfold radial
      rw [norm_mul,hn,mul_one,← Complex.ofReal_mul,← Complex.ofReal_one,← Complex.ofReal_sub,
        Complex.norm_real,Real.norm_eq_abs,abs_of_pos]
      unfold sign
      split <;> linarith
    have hne (x : ℝ) : rot x - radial S e a ≠ 0 := by
      intro h
      have h1 := congrArg norm (sub_eq_zero.mp h)
      rw [norm_rot,hr] at h1
      unfold sign at h1
      split at h1 <;> linarith
    have hw := (factor_winding _ hne).mul (ih (fun b hb => hu b (Finset.mem_insert_of_mem hb)))
    rw [hr] at hw
    by_cases h : a ∈ S
    · rw [if_pos (by simp [sign,h,he])] at hw
      have hnot : a ∉ D ∩ S := by simp [ha]
      simpa [model,Finset.prod_insert ha,Finset.insert_inter_of_mem h,hnot,add_comm] using hw
    · rw [if_neg (by simp [sign,h,he.le])] at hw
      simpa [model,Finset.prod_insert ha,Finset.insert_inter_of_notMem h] using hw


/-- A hypothetical zero in this deformation forces both equations below.
The second is continuous even at e = 0 and rules out both equations
holding there. This avoids differentiation of a moving zero. -/
def test (d : ℕ) (e : ℝ) (x : ℝ) (A : ℂ) : ℝ :=
  ‖rot x ^ d - 1 + e * A‖ + |2*A.re - e * ‖A‖^2|

theorem test_zero (d : ℕ) {e x : ℝ} (he : 0 < e) (A : ℂ)
    (h : rot x ^ d - 1 + e * A = 0) : test d e x A = 0 := by
  have eq : rot x ^ d = 1 - (e:ℂ)*A := by linear_combination h
  have hn := congrArg Complex.normSq eq
  rw [← Complex.sq_norm,norm_pow,norm_rot,one_pow,one_pow,Complex.normSq_sub,
    Complex.normSq_mul, Complex.normSq_ofReal] at hn
  simp [← Complex.sq_norm] at hn
  have hz : 2*A.re - e * ‖A‖^2 = 0 := by
    apply mul_left_cancel₀ he.ne'
    nlinarith
  simp [test,h,hz]

theorem compare_grid {d : ℕ} (hd : 0 < d) {S : Finset ℂ} (hs : S ⊆ sites d)
    (R : ℝ × ℝ → ℂ) (hc : Continuous R)
    (hp : ∀ e : ℝ, Function.Periodic (fun x => rot x ^ d - 1 + e * R (e,x)) lap)
    (hr : ∀ x, rot x ∈ sites d → (R (0,x)).re = sign S (rot x) * d) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ e : ℝ, 0 < e → e < δ →
      HasWinding (fun x => rot x ^ d - 1 + e * R (e,x)) (S.card : ℤ) := by
  obtain ⟨M,hM,hm,hm0⟩ := model_data hd S
  let A (e x v : ℝ) := (1-(v:ℂ))*M (e,rot x) + v*R (e,x)
  let F (p : ℝ × ℝ × ℝ) := test d p.1 p.2.1 (A p.1 p.2.1 p.2.2)
  have cf : Continuous F := by unfold F test A rot; fun_prop
  have nz (x v : ℝ) : F (0,x,v) ≠ 0 := by
    by_cases h : rot x ∈ sites d
    · have er := hr x h
      have ea : (A 0 x v).re = sign S (rot x) * d := by
        simp [A,hm0 _ h,er]
        ring
      have ne : sign S (rot x) ≠ 0 := by unfold sign; split <;> norm_num
      simp [F,test,ea,(site hd _).mp h,ne,hd.ne']
    · have hn := mt (site hd _).mpr h
      simp [F,test]
      exact (add_pos_of_pos_of_nonneg (norm_pos_iff.mpr (sub_ne_zero.mpr hn)) (by positivity)).ne'
  obtain ⟨U,V,hu,_,u0,hv,hsub⟩ := generalized_tube_lemma
    (isCompact_singleton (x := (0:ℝ)))
    ((isCompact_Icc (a := (0:ℝ)) (b := lap)).prod (isCompact_Icc (a := (0:ℝ)) (b := 1)))
    (isOpen_ne_fun cf (continuous_const (y := 0))) (by
      rintro ⟨e,x,v⟩ ⟨he,_⟩
      change e = 0 at he
      subst e
      exact nz x v)
  obtain ⟨a,ha,hb⟩ := Metric.isOpen_iff.mp hu 0 (u0 rfl)
  refine ⟨min a 1,lt_min ha zero_lt_one,?_⟩
  intro e he hl
  have hU : e ∈ U := hb (by
    rw [Metric.mem_ball,Real.dist_eq,sub_zero,abs_of_pos he]; exact (lt_min_iff.mp hl).1)
  let H (p : ℝ × ℝ) := rot p.2 ^ d - 1 + e * A e p.2 (weight p.1)
  have mix (u x : ℝ) : H (u,x) =
      (1-(weight u:ℂ))*model (sites d) S e (rot x) +
      weight u*(rot x ^ d - 1 + e * R (e,x)) := by
    unfold H A
    rw [hm]
    ring
  have per (u : ℝ) : Function.Periodic (fun x => H (u,x)) lap := by
    intro x
    change H (u,x+lap) = H (u,x)
    rw [mix,mix,rot_period x]
    have hh := hp e x
    dsimp only at hh
    rw [rot_period x] at hh
    rw [hh]
  have safe (p : ℝ × ℝ) : H p ≠ 0 := by
    obtain ⟨u,x⟩ := p
    obtain ⟨y,hy,eq⟩ := (per u).exists_mem_Ico₀ Real.two_pi_pos x
    change H (u,x) = H (u,y) at eq
    rw [eq]
    have good : F (e,y,weight u) ≠ 0 := hsub
      (show (e,y,weight u) ∈ U ×ˢ V from ⟨hU,hv ⟨⟨hy.1,hy.2.le⟩,weight_bounds u⟩⟩)
    intro bad
    exact good (test_zero d he _ bad)
  have h0 : HasWinding (fun x => H (0,x)) (S.card:ℤ) := by
    simp only [mix]
    simpa [weight,Finset.inter_eq_right.mpr hs] using
      model_winding (D := sites d) (S := S) he (lt_min_iff.mp hl).2 (fun _ h => site_unit hd h)
  have hw := winding_path H (by unfold H A weight rot; fun_prop) per safe 0 (π/2) _ h0
  simpa [mix,weight] using hw

#print axioms site
#print axioms site_unit
#print axioms nodup_sites
#print axioms size_sites
#print axioms grid_poly
#print axioms grid_eval
#print axioms grid_der
#print axioms sign_sq
#print axioms model_expansion
#print axioms model_data
#print axioms model_winding
#print axioms test_zero
#print axioms compare_grid
end Shared
end
