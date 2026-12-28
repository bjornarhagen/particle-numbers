import Revival
import Mathlib.Tactic.Linarith

/- Constructive direction away from returns. Uses compactness to choose a
   sufficiently small vertical amplitude. No explicit numerical tolerance. -/
noncomputable section
open Real
open Complex (I)
namespace Study677

/-- A nonvanishing deformation, periodic in the position variable, preserves
the logarithmic increment. The deformation parameter may run over all reals. -/
theorem winding_path (H : ℝ × ℝ → ℂ) (hc : Continuous H)
    (hp : ∀ u, Function.Periodic (fun x => H (u,x)) lap)
    (hn : ∀ p, H p ≠ 0) (u v : ℝ) (n : ℤ)
    (h : HasWinding (fun x => H (u,x)) n) : HasWinding (fun x => H (v,x)) n := by
  let g : C(ℝ × ℝ, ℂ) := ⟨H,hc⟩
  obtain ⟨L, ⟨_, hL⟩, _⟩ :=
    Complex.isCoveringMapOn_exp.existsUnique_continuousMap_lifts g (a₀ := (0,0))
      (e₀ := Complex.log (H (0,0))) (Complex.exp_log (hn _)) (fun p => hn p)
  have ex (p : ℝ × ℝ) : Complex.exp (L p) = H p := congrFun hL p
  obtain ⟨k, hk⟩ := Complex.exp_eq_exp_iff_exists_int.mp
    (show Complex.exp (L (u,lap)) = Complex.exp (L (u,0)) by
      rw [ex, ex]; simpa using hp u 0)
  have hu : HasWinding (fun x => H (u,x)) k :=
    ⟨hp u, fun x => L (u,x), by fun_prop, fun _ => ex _, hk⟩
  rw [h.unique hu]
  refine ⟨hp v, fun x => L (v,x), by fun_prop, fun _ => ex _, ?_⟩
  have e := log_difference (L := fun w => L (w, lap)) (M := fun w => L (w,0))
    (by fun_prop) (by fun_prop) (fun w => by rw [ex,ex]; simpa using hp w 0) v u
  rw [hk, add_sub_cancel_left] at e
  exact sub_eq_iff_eq_add'.mp e

theorem even_winding {f : ℝ → ℂ} (hc : Continuous f) (hp : Function.Periodic f lap)
    (hn : ∀ x, f x ≠ 0) (he : ∀ x, f (-x) = f x) : HasWinding f 0 := by
  obtain ⟨_, _, L, hl, el, _⟩ := exists_winding hc hp hn
  refine ⟨hp,L,hl,el,?_⟩
  have e := log_difference (L := fun x => L (lap - x)) (M := L)
    (by fun_prop) hl (fun x => by
      rw [el,el,show lap - x = -x + lap by ring,hp (-x),he]) 0 (lap/2)
  rw [sub_zero,show lap - lap / 2 = lap / 2 by ring,sub_self] at e
  simpa using sub_eq_zero.mp e

/-- By compactness the zero-free slice has a uniform open neighborhood. -/
theorem small_safe (H : ℝ × ℝ → ℂ) (hc : Continuous H)
    (hp : ∀ u, Function.Periodic (fun x => H (u,x)) lap)
    (hn : ∀ x, H (0,x) ≠ 0) :
    ∃ d : ℝ, 0 < d ∧ ∀ u, 0 ≤ u → u ≤ d → ∀ x, H (u,x) ≠ 0 := by
  obtain ⟨U,V,hu,_,u0,hv,hs⟩ := generalized_tube_lemma
    (isCompact_singleton (x := (0:ℝ))) (isCompact_Icc (a := (0:ℝ)) (b := lap))
    (isOpen_ne_fun hc (continuous_const (y := (0:ℂ)))) (by
      rintro ⟨y,x⟩ ⟨hy,_⟩
      change y = 0 at hy
      subst y
      exact hn x)
  obtain ⟨d,hd,hb⟩ := Metric.isOpen_iff.mp hu 0 (u0 rfl)
  refine ⟨d/2,by positivity,?_⟩
  intro u lo hi x
  obtain ⟨y,hy,ey⟩ := (hp u).exists_mem_Ico₀ Real.two_pi_pos x
  change H (u,x) = H (u,y) at ey
  rw [ey]
  have hu' : u ∈ U := hb (by
    rw [Metric.mem_ball,Real.dist_eq,sub_zero,abs_of_nonneg lo]; linarith)
  exact hs (show (u,y) ∈ U ×ˢ V from ⟨hu',hv ⟨hy.1,hy.2.le⟩⟩)

def weight (u : ℝ) : ℝ := sin u ^ 2
theorem weight_bounds (u : ℝ) : 0 ≤ weight u ∧ weight u ≤ 1 := by
  unfold weight
  exact ⟨sq_nonneg _,by nlinarith [sin_sq_add_cos_sq u,sq_nonneg (cos u)]⟩

theorem start_safe (H : ℝ × ℝ → ℂ) (hc : Continuous H)
    (hp : ∀ u, Function.Periodic (fun x => H (u,x)) lap)
    (hn : ∀ x, H (0,x) ≠ 0) (he : ∀ x, H (0,-x) = H (0,x)) :
    ∃ d : ℝ, 0 < d ∧ HasWinding (fun x => H (d,x)) 0 := by
  obtain ⟨d,hd,hs⟩ := small_safe H hc hp hn
  let P (p : ℝ × ℝ) := H (d * weight p.1,p.2)
  have hn' (p : ℝ × ℝ) : P p ≠ 0 := hs _
    (mul_nonneg hd.le (weight_bounds _).1) (mul_le_of_le_one_right hd.le (weight_bounds _).2) _
  have hz : HasWinding (fun x => P (0,x)) 0 := by
    simpa [P,weight] using even_winding (f := fun x => H (0,x)) (by fun_prop) (hp 0) hn he
  refine ⟨d,hd,?_⟩
  simpa [P,weight] using winding_path P (by unfold P weight; fun_prop)
    (fun u => hp (d * weight u)) hn' 0 (π/2) 0 hz


def rot (u : ℝ) : ℂ := Complex.exp (u * I)

theorem rot_formula (u : ℝ) : rot u = ↑(cos u) + ↑(sin u) * I := by
  simp only [rot,Complex.exp_mul_I,Complex.ofReal_cos,Complex.ofReal_sin]

/-- Signed target j is used in place of a separate sign and magnitude. -/
def shape (j : ℤ) (t b e x : ℝ) : ℂ :=
  1/2 + rot ((j:ℝ)^2*t) * (↑(cos (j*x)) + (e:ℂ)*↑(sin (j*x))*I)
    + b * rot t * ↑(cos x)

theorem shape_periodic (j : ℤ) (t b e : ℝ) : Function.Periodic (shape j t b e) lap := by
  intro x
  unfold shape lap
  rw [mul_add (j:ℝ) x (2*π), cos_add_int_mul_two_pi, sin_add_int_mul_two_pi, cos_add_two_pi]

theorem quarter (j : ℤ) (x : ℝ) (h : cos x = 0) :
    cos (j*x) = 0 ∨ cos (j*x) = 1 ∨ cos (j*x) = -1 := by
  have h2 : sin (2*x) = 0 := by rw [sin_two_mul,h]; ring
  obtain ⟨n,hn⟩ := Real.sin_eq_zero_iff.mp h2
  have hz : sin (2 * (j*x)) = 0 := by
    apply Real.sin_eq_zero_iff.mpr
    refine ⟨j*n, ?_⟩
    rw [Int.cast_mul,mul_assoc,hn]
    ring
  rw [sin_two_mul,mul_assoc,mul_eq_zero_iff_left (by norm_num : (2:ℝ) ≠ 0)] at hz
  rcases mul_eq_zero.mp hz with h1 | h1
  · exact Or.inr (sin_eq_zero_iff_cos_eq.mp h1)
  · exact Or.inl h1

def repair (j : ℤ) (t : ℝ) : ℝ := if sin ((j:ℝ)^2*t) = 0 then 1/4 else 0

theorem base_ne (j : ℤ) (t : ℝ) (ht : sin t ≠ 0) (x : ℝ) :
    shape j t (repair j t) 0 x ≠ 0 := by
  intro h
  have he := congrArg Complex.re h
  have hi := congrArg Complex.im h
  simp [shape,rot_formula,-Complex.ofReal_cos,-Complex.ofReal_sin] at he hi
  by_cases ha : sin ((j:ℝ)^2*t) = 0
  · simp [repair,ha] at he hi
    have hx : cos x = 0 := by
      exact hi.resolve_left ht
    rw [hx] at he
    rcases quarter j x hx with hx' | hx' | hx' <;>
      rcases Real.sin_eq_zero_iff_cos_eq.mp ha with hc | hc <;> rw [hx',hc] at he <;> norm_num at he
  · simp [repair,ha] at he hi
    rw [hi] at he
    norm_num at he

theorem launch_winding (j : ℤ) (t : ℝ) (ht : sin t ≠ 0) :
    ∃ e : ℝ, 0 < e ∧ HasWinding (shape j t (repair j t) e) 0 := by
  apply start_safe (fun p => shape j t (repair j t) p.1 p.2)
  · unfold shape rot
    fun_prop
  · exact shape_periodic j t _
  · exact base_ne j t ht
  · intro x
    simp [shape]

/-- Straight path from the signed unit mode to the final ellipse, with
horizontal displacement and vertical compression varied together. -/
def landing (j : ℤ) (b e v x : ℝ) : ℂ :=
  ↑(v * (1/2 + b*cos x) + cos (j*x) : ℝ) + ↑((1-v+v*e)*sin (j*x) : ℝ)*I

theorem landing_ne (j : ℤ) (b e v x : ℝ) (hb : b = 0 ∨ b = 1/4)
    (he : 0 < e) (hv : 0 ≤ v ∧ v ≤ 1) : landing j b e v x ≠ 0 := by
  intro h
  have hr := congrArg Complex.re h
  have hi := congrArg Complex.im h
  simp only [landing,Complex.add_re,Complex.add_im, Complex.ofReal_re,Complex.ofReal_im,
    Complex.mul_I_re,Complex.mul_I_im,Complex.zero_re,Complex.zero_im,neg_zero,zero_add,add_zero] at hr hi
  have hpos : 0 < 1 - v + v * e := by
    rcases hv.2.eq_or_lt with eq|lt
    · simpa [eq]
    · exact add_pos_of_pos_of_nonneg (sub_pos.mpr lt) (mul_nonneg hv.1 he.le)
  have hs := (mul_eq_zero.mp hi).resolve_left hpos.ne'
  have hl : 0 ≤ 1/2 + b*cos x ∧ 1/2 + b*cos x ≤ 3/4 := by
    rcases hb with rfl|rfl <;> constructor <;> linarith [cos_le_one x,neg_one_le_cos x]
  have hl' := mul_nonneg hv.1 hl.1
  have hu := mul_le_of_le_one_left hl.1 hv.2
  rcases sin_eq_zero_iff_cos_eq.mp hs with hh|hh <;> linarith [hl.2]

theorem final_winding (j : ℤ) (t e : ℝ) (he : 0 < e) :
    HasWinding (shape j 0 (repair j t) e) j := by
  let b := repair j t
  have hb : b = 0 ∨ b = 1/4 := by unfold b repair; split <;> simp
  let H (p : ℝ × ℝ) := landing j b e (weight p.1) p.2
  have hp (u : ℝ) : Function.Periodic (fun x => H (u,x)) lap := by
    intro x
    change landing j b e (weight u) (x + lap) = landing j b e (weight u) x
    unfold landing lap
    rw [mul_add (j:ℝ) x (2*π), cos_add_int_mul_two_pi,sin_add_int_mul_two_pi,cos_add_two_pi]
  have h0 : (fun x => H (0,x)) = fun x : ℝ => Complex.exp ((j:ℂ)*x*I) := by
    funext x
    simp [H,landing,weight,Complex.exp_mul_I]
  have h1 : (fun x => H (π/2,x)) = shape j 0 b e := by
    funext x
    simp [H,landing,weight,shape,rot]
    ring
  change HasWinding (shape j 0 b e) j
  rw [← h1]
  exact winding_path H (by unfold H landing weight; fun_prop) hp
    (fun p => landing_ne _ b e _ _ hb he (weight_bounds p.1)) 0 (π/2) j (h0.symm ▸ mode_winding j)


def atom (p : ℤ) (a : ℂ) (j : ℤ) : ℂ := if j = p then a else 0

theorem wave_add (S : Finset ℤ) (c d : ℤ → ℂ) (u x : ℝ) :
    wave S (c+d) u x = wave S c u x + wave S d u x := by
  simp only [wave,Pi.add_apply,add_mul,Finset.sum_add_distrib]

theorem wave_atom {S : Finset ℤ} {p : ℤ} (a : ℂ) (u x : ℝ) (hp : p ∈ S) :
    wave S (atom p a) u x = a * rot (-((p:ℝ)^2)*u) * rot (p*x) := by
  simp [wave,atom,rot,ite_mul,hp]

theorem rot_add (x y : ℝ) : rot (x+y) = rot x * rot y := by
  simp only [rot,Complex.ofReal_add,add_mul,Complex.exp_add]

/-- Two opposite modes, phased so that the wait u subtracts from t. -/
def pair (p : ℤ) (t e : ℝ) : ℤ → ℂ :=
  atom p ((1+(e:ℂ))/2 * rot ((p:ℝ)^2*t)) +
  atom (-p) ((1-(e:ℂ))/2 * rot ((p:ℝ)^2*t))

theorem wave_pair (S : Finset ℤ) (p : ℤ) (t e u x : ℝ)
    (hp : p ∈ S) (hm : -p ∈ S) :
    wave S (pair p t e) u x = rot ((p:ℝ)^2*(t-u)) *
      (↑(cos (p*x)) + (e:ℂ)*↑(sin (p*x))*I) := by
  unfold pair
  rw [wave_add,wave_atom _ _ _ hp,wave_atom _ _ _ hm,Int.cast_neg,neg_sq,neg_mul (p:ℝ) x,
    show (p:ℝ)^2*(t-u) = (p:ℝ)^2*t + (-((p:ℝ)^2))*u by ring,rot_add,
    rot_formula (p*x),rot_formula (-(p*x)),cos_neg,sin_neg,Complex.ofReal_neg]
  ring

theorem wave_scale (S : Finset ℤ) (c : ℤ → ℂ) (a : ℂ) (u x : ℝ) :
    wave S (a • c) u x = a * wave S c u x := by
  simp only [wave,Pi.smul_apply,smul_eq_mul,mul_assoc,Finset.mul_sum]

def witness (j : ℤ) (t e : ℝ) : ℤ → ℂ :=
  atom 0 (1/2) + pair j t e + (repair j t : ℂ) • pair 1 t 0

theorem wave_witness (K : ℕ) (j : ℤ) (t e u : ℝ)
    (hj : j ∈ band K) (hne : j ≠ 0) :
    wave (band K) (witness j t e) u = shape j (t-u) (repair j t) e := by
  have hz : (0 : ℤ) ∈ band K := by simp [band]
  have hm : -j ∈ band K := by simp only [band,Finset.mem_Icc] at hj ⊢; omega
  have hp : (1 : ℤ) ∈ band K := by simp only [band,Finset.mem_Icc] at hj ⊢; omega
  have hn : (-1 : ℤ) ∈ band K := by simp only [band,Finset.mem_Icc] at hj ⊢; omega
  funext x
  unfold witness
  rw [wave_add,wave_add,wave_atom _ _ _ hz,wave_pair _ _ _ _ _ _ hj hm,wave_scale,
    wave_pair _ _ _ _ _ _ hp hn]
  simp [shape,show rot 0 = 1 by simp [rot],mul_assoc]

/-- Constructive direction for all eligible waits. The sign of j is unrestricted. -/
theorem attainable {K : ℕ} {t : ℝ} (ht : ∀ m : ℤ, t ≠ m * π)
    {j : ℤ} (hj : -(K : ℤ) ≤ j ∧ j ≤ (K : ℤ)) : j ∈ outcomes K t := by
  by_cases h : j = 0
  · subst j; exact zero_attainable _ _
  have hs : sin t ≠ 0 := by
    intro hh
    obtain ⟨m,hm⟩ := Real.sin_eq_zero_iff.mp hh
    exact ht m hm.symm
  have hm : j ∈ band K := Finset.mem_Icc.mpr hj
  obtain ⟨e,he,hstart⟩ := launch_winding j t hs
  refine ⟨witness j t e, ?_, ?_⟩
  · rw [wave_witness _ _ _ _ _ hm h, sub_zero]
    exact hstart
  · rw [wave_witness _ _ _ _ _ hm h, sub_self]
    exact final_winding j t e he

#print axioms winding_path
#print axioms even_winding
#print axioms small_safe
#print axioms weight_bounds
#print axioms start_safe
#print axioms rot_formula
#print axioms shape_periodic
#print axioms quarter
#print axioms base_ne
#print axioms launch_winding
#print axioms landing_ne
#print axioms final_winding
#print axioms wave_add
#print axioms wave_atom
#print axioms rot_add
#print axioms wave_pair
#print axioms wave_scale
#print axioms wave_witness
#print axioms attainable
end Study677
end
