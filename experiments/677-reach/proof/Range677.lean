import Attainment
import Mathlib.Analysis.Complex.Polynomial.Basic

/- Root count and exact free range. Independent of the choice of launch
   for the upper bound. Factors include multiplicity. -/
noncomputable section
open Real
open Complex (I)
namespace Study677

theorem HasWinding.mul {f g : ℝ → ℂ} {n k : ℤ}
    (h : HasWinding f n) (h' : HasWinding g k) :
    HasWinding (fun x => f x * g x) (n + k) := by
  obtain ⟨hp,L,hl,el,il⟩ := h
  obtain ⟨hq,M,hm,em,im⟩ := h'
  refine ⟨fun x => by simp only [hp x,hq x], fun x => L x + M x, hl.add hm,?_,?_⟩
  · intro x
    rw [Complex.exp_add,el,em]
  · dsimp
    rw [il,im,Int.cast_add]
    ring

theorem const_winding {a : ℂ} (h : a ≠ 0) : HasWinding (fun _ => a) 0 :=
  ⟨fun _ => rfl, fun _ => Complex.log a, continuous_const, fun _ => Complex.exp_log h, by simp⟩

theorem rot_period : Function.Periodic rot lap := by
  intro x
  rw [rot_add]
  simp [rot,lap,Complex.exp_two_pi_mul_I]

theorem norm_rot (x : ℝ) : ‖rot x‖ = 1 := Complex.norm_exp_ofReal_mul_I x

theorem norm_weight (x : ℝ) : ‖(weight x : ℂ)‖ ≤ 1 := by
  rw [Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg (weight_bounds x).1]
  exact (weight_bounds x).2

/-- A translated unit circle makes one turn for a root inside, zero outside.
A boundary root contradicts the premise that the factor is zero-free. -/
theorem factor_winding (a : ℂ) (h : ∀ x, rot x - a ≠ 0) :
    HasWinding (fun x => rot x - a) (if ‖a‖ < 1 then 1 else 0) := by
  rcases lt_trichotomy ‖a‖ 1 with hin|heq|hout
  · rw [if_pos hin]
    let H (p : ℝ × ℝ) := rot p.2 - weight p.1 * a
    have hp (u : ℝ) : Function.Periodic (fun x => H (u,x)) lap :=
      fun x => by simp only [H,rot_period x]
    have hz (p : ℝ × ℝ) : H p ≠ 0 := by
      intro e
      have he := congrArg norm (sub_eq_zero.mp e)
      rw [norm_rot,norm_mul] at he
      exact (ne_of_lt ((mul_le_of_le_one_left (norm_nonneg a) (norm_weight p.1)).trans_lt hin)) he.symm
    have h0 : HasWinding (fun x => H (0,x)) 1 := by
      simpa [H,weight,rot] using mode_winding 1
    simpa [H,weight] using winding_path H (by unfold H weight rot; fun_prop) hp hz 0 (π/2) 1 h0
  · have ha := Complex.norm_mul_exp_arg_mul_I a
    rw [heq, Complex.ofReal_one,one_mul] at ha
    exact (h a.arg (sub_eq_zero.mpr ha)).elim
  · rw [if_neg hout.not_gt]
    let H (p : ℝ × ℝ) := weight p.1 * rot p.2 - a
    have hp (u : ℝ) : Function.Periodic (fun x => H (u,x)) lap :=
      fun x => by simp only [H,rot_period x]
    have hz (p : ℝ × ℝ) : H p ≠ 0 := by
      intro e
      have he := congrArg norm (sub_eq_zero.mp e)
      rw [norm_mul,norm_rot,mul_one] at he
      exact ((norm_weight p.1).trans_lt hout).ne he
    have ha : a ≠ 0 := by intro ha; norm_num [ha] at hout
    have h0 : HasWinding (fun x => H (0,x)) 0 := by
      simpa [H,weight] using const_winding (neg_ne_zero.mpr ha)
    simpa [H,weight] using winding_path H (by unfold H weight rot; fun_prop) hp hz 0 (π/2) 0 h0

def factors (s : Multiset ℂ) (x : ℝ) := (s.map (fun a => rot x - a)).prod
def inside (s : Multiset ℂ) : ℕ := (s.filter (fun a => ‖a‖ < 1)).card

theorem inside_le (s : Multiset ℂ) : inside s ≤ s.card :=
  Multiset.card_le_card (Multiset.filter_le _ _)

theorem factors_winding (s : Multiset ℂ) (h : ∀ x, factors s x ≠ 0) :
    HasWinding (factors s) (inside s : ℤ) := by
  induction s using Multiset.induction_on with
  | empty => simpa [inside, factors] using const_winding (one_ne_zero : (1:ℂ) ≠ 0)
  | cons a s ih =>
    have eq : factors (a ::ₘ s) = fun x => (rot x - a) * factors s x := by
      funext x
      simp [factors]
    rw [eq] at h ⊢
    have ha (x : ℝ) : rot x - a ≠ 0 := left_ne_zero_of_mul (h x)
    have hs (x : ℝ) : factors s x ≠ 0 := right_ne_zero_of_mul (h x)
    have hn := (factor_winding a ha).mul (ih hs)
    by_cases e : ‖a‖ < 1
    · simpa [inside,e,add_comm] using hn
    · simpa [inside,e] using hn

open Polynomial in
theorem polynomial_winding (P : Polynomial ℂ) (h : ∀ x, P.eval (rot x) ≠ 0) :
    HasWinding (fun x => P.eval (rot x)) (inside P.roots : ℤ) := by
  have eq : (fun x => P.eval (rot x)) = fun x => P.leadingCoeff * factors P.roots x :=
    funext fun x => (IsAlgClosed.splits P).eval_eq_prod_roots (rot x)
  have hh (x : ℝ) : P.leadingCoeff * factors P.roots x ≠ 0 := by
    rw [← show P.eval (rot x) = _ from congrFun eq x]
    exact h x
  rw [eq]
  simpa using (const_winding (left_ne_zero_of_mul (hh 0))).mul
    (factors_winding P.roots (fun x => right_ne_zero_of_mul (hh x)))

/-- Multiplying the wave by z^K shifts all its frequencies to natural exponents. -/
def shifted (K : ℕ) (c : ℤ → ℂ) (t : ℝ) : Polynomial ℂ :=
  ∑ j ∈ band K, Polynomial.monomial (j+K).toNat
    (c j * Complex.exp (-((j:ℂ)^2)*t*I))

theorem shifted_degree (K : ℕ) (c : ℤ → ℂ) (t : ℝ) :
    (shifted K c t).natDegree ≤ 2*K := by
  apply Polynomial.natDegree_sum_le_of_forall_le
  intro j hj
  have h := Finset.mem_Icc.mp hj
  exact (Polynomial.natDegree_monomial_le _).trans (by omega)

theorem shifted_eval (K : ℕ) (c : ℤ → ℂ) (t x : ℝ) :
    (shifted K c t).eval (rot x) =
      wave (band K) c t x * Complex.exp (((K:ℤ):ℂ)*x*I) := by
  unfold shifted wave
  rw [Polynomial.eval_finset_sum, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro j hj
  have h := Finset.mem_Icc.mp hj
  have hcast : ((j+(K:ℤ)).toNat : ℂ) = (j:ℂ) + ((K:ℤ):ℂ) := by
    have hh : ((j+(K:ℤ)).toNat : ℤ) = j + (K:ℤ) := by omega
    exact_mod_cast hh
  rw [Polynomial.eval_monomial,rot,← Complex.exp_nat_mul,mul_assoc
    (c j * Complex.exp (-((j:ℂ)^2)*t*I)),← Complex.exp_add,hcast]
  congr 2
  ring

/-- The disk count formula holds at any read time, independently of launch winding. -/
theorem disk_count {K : ℕ} {c : ℤ → ℂ} {t : ℝ} {n : ℤ}
    (h : HasWinding (wave (band K) c t) n) :
    n + (K:ℤ) = (inside (shifted K c t).roots : ℤ) := by
  have e : (fun x => (shifted K c t).eval (rot x)) =
      (fun x => wave (band K) c t x * Complex.exp (((K:ℤ):ℂ)*x*I)) := funext (shifted_eval K c t)
  have hw := h.mul (mode_winding (K:ℤ))
  rw [← e] at hw
  exact hw.unique (polynomial_winding _ hw.nonzero)

theorem band_bound {K : ℕ} {c : ℤ → ℂ} {t : ℝ} {n : ℤ}
    (h : HasWinding (wave (band K) c t) n) :
    -(K:ℤ) ≤ n ∧ n ≤ (K:ℤ) := by
  have h1 := disk_count h
  have h2 := (inside_le (shifted K c t).roots).trans
    ((Polynomial.card_roots' _).trans (shifted_degree K c t))
  omega

theorem outcomes_away_from_returns (K : ℕ) (t : ℝ) (ht : ∀ m : ℤ, t ≠ m * π) :
    outcomes K t = Set.Icc (-(K:ℤ)) (K:ℤ) := by
  ext n
  constructor
  · rintro ⟨_,_,hn⟩
    exact band_bound hn
  · exact attainable ht

open scoped Classical in
/-- Both branches of the qualitative free range theorem. -/
theorem full_range (K : ℕ) (t : ℝ) :
    outcomes K t = if ∃ m : ℤ, t = m * π then ({0} : Set ℤ)
      else Set.Icc (-(K:ℤ)) (K:ℤ) := by
  split
  · rename_i h
    obtain ⟨m,rfl⟩ := h
    exact outcomes_at_revived_times K m
  · rename_i h
    exact outcomes_away_from_returns K t (fun m hm => h ⟨m,hm⟩)

#print axioms HasWinding.mul
#print axioms const_winding
#print axioms rot_period
#print axioms norm_rot
#print axioms norm_weight
#print axioms factor_winding
#print axioms inside_le
#print axioms factors_winding
#print axioms polynomial_winding
#print axioms shifted_degree
#print axioms shifted_eval
#print axioms disk_count
#print axioms band_bound
#print axioms outcomes_away_from_returns
#print axioms full_range
end Study677
end
