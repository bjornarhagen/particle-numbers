import Mathlib.Analysis.Complex.CoveringMap
import Mathlib.Topology.Homotopy.Lifting
import Mathlib.Analysis.Convex.Contractible
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Particle Numbers, Study 677. Continuous logarithms on the unwrapped
   ring measure turns. The starting point is fixed at zero in the definition.
   Translation invariance is proved below, not built into that definition. -/

noncomputable section
open Real
open Complex (I)
namespace Study677

theorem squareParity (j : Int) : (j * j) % 2 = j % 2 := by
  rw [Int.mul_emod j j 2]
  have h : j % 2 = 0 ∨ j % 2 = 1 := by omega
  rcases h with h | h
  · simp [h]
  · simp [h]


def lap : ℝ := 2 * π
def turn : ℂ := 2 * (π : ℂ) * I

theorem turn_ne : turn ≠ 0 :=
  mul_ne_zero (mul_ne_zero two_ne_zero (Complex.ofReal_ne_zero.mpr Real.pi_ne_zero))
    Complex.I_ne_zero

/-- A winding certificate consists of a periodic wave, a continuous logarithm
and the signed increment at the two endpoints of one specific lap. -/
def HasWinding (f : ℝ → ℂ) (n : ℤ) : Prop :=
  Function.Periodic f lap ∧
  ∃ L : ℝ → ℂ, Continuous L ∧ (∀ x, Complex.exp (L x) = f x) ∧
    L lap = L 0 + (n : ℂ) * turn

theorem HasWinding.nonzero {f : ℝ → ℂ} {n : ℤ} (h : HasWinding f n) (x : ℝ) :
    f x ≠ 0 := by
  obtain ⟨_, L, _, hl, _⟩ := h
  rw [← hl]
  exact Complex.exp_ne_zero _

/-- This uses the exponential covering map over the punctured plane.
The domain is the real line, not the quotient circle. -/
theorem exists_winding {f : ℝ → ℂ} (hf : Continuous f) (hp : Function.Periodic f lap)
    (hn : ∀ x, f x ≠ 0) : ∃ n : ℤ, HasWinding f n := by
  let g : C(ℝ, ℂ) := ⟨f, hf⟩
  obtain ⟨L, ⟨_, hL⟩, _⟩ :=
    Complex.isCoveringMapOn_exp.existsUnique_continuousMap_lifts g (a₀ := 0)
      (e₀ := Complex.log (f 0)) (Complex.exp_log (hn 0)) (fun x => hn x)
  have ex (x : ℝ) : Complex.exp (L x) = f x := congrFun hL x
  have hh : Complex.exp (L lap) = Complex.exp (L 0) := by
    rw [ex, ex]
    simpa using hp 0
  obtain ⟨n, en⟩ := Complex.exp_eq_exp_iff_exists_int.mp hh
  exact ⟨n, hp, L, L.continuous, ex, en⟩

/-- Any two continuous logarithms of the same function differ by a constant.
This also works with any preconnected parameter space, for later reuse. -/
theorem log_difference {X : Type} [TopologicalSpace X] [PreconnectedSpace X]
    {L M : X → ℂ} (hl : Continuous L) (hm : Continuous M)
    (e : ∀ x, Complex.exp (L x) = Complex.exp (M x)) (x a : X) :
    L x - M x = L a - M a := by
  have one (y : X) : Complex.exp (L y - M y) = 1 := by
    rw [Complex.exp_sub, e, div_self (Complex.exp_ne_zero _)]
  have eq : (fun y => L y - M y) = (fun _ : X => L a - M a) := by
    refine Complex.isCoveringMap_exp.eq_of_comp_eq (hl.sub hm) continuous_const ?_ a rfl
    funext y
    apply Subtype.ext
    exact (one y).trans (one a).symm
  exact congrFun eq x

theorem HasWinding.unique {f : ℝ → ℂ} {n k : ℤ}
    (h : HasWinding f n) (h' : HasWinding f k) : n = k := by
  obtain ⟨_, L, hl, el, nl⟩ := h
  obtain ⟨_, M, hm, em, km⟩ := h'
  have eq := log_difference hl hm (fun x => (el x).trans (em x).symm) lap 0
  rw [nl, km] at eq
  apply Int.cast_inj (α := ℂ) |>.mp
  apply mul_right_cancel₀ turn_ne
  calc
    (n : ℂ) * turn =
        (L 0 + n * turn - (M 0 + k * turn)) - (L 0 - M 0) + k * turn := by ring
    _ = (k : ℂ) * turn := by rw [eq]; ring

theorem unique_winding {f : ℝ → ℂ} (hf : Continuous f) (hp : Function.Periodic f lap)
    (hn : ∀ x, f x ≠ 0) : ∃! n : ℤ, HasWinding f n := by
  obtain ⟨n,h⟩ := exists_winding hf hp hn
  exact ⟨n,h,fun _ hk => hk.unique h⟩

/-- The lap increment for an arbitrary starting point follows from periodicity. -/
theorem HasWinding.shift {f : ℝ → ℂ} {n : ℤ} (h : HasWinding f n) (a : ℝ) :
    HasWinding (fun x => f (x - a)) n := by
  obtain ⟨hp,L,hl,el,nl⟩ := h
  have inc (x : ℝ) : L (x + lap) - L x = n * turn := by
    have eq := log_difference (L := fun y => L (y + lap)) (M := L)
      (hl.comp (continuous_id.add continuous_const)) hl
      (fun y => by rw [el, el, hp y]) x 0
    simpa [zero_add, nl] using eq
  refine ⟨?_, fun x => L (x - a), hl.comp (continuous_id.sub continuous_const),
    fun x => el _, ?_⟩
  · intro x
    change f (x + lap - a) = f (x - a)
    rw [show x + lap - a = x - a + lap by ring, hp (x - a)]
  · change L (lap - a) = L (0 - a) + n * turn
    rw [show lap - a = 0 - a + lap by ring, sub_eq_iff_eq_add'.mp (inc (0 - a))]

theorem shift_iff {f : ℝ → ℂ} {n : ℤ} (a : ℝ) :
    HasWinding (fun x => f (x - a)) n ↔ HasWinding f n := by
  constructor
  · intro h
    simpa using h.shift (-a)
  · exact fun h => h.shift a

/-- Finite Fourier evolution. No restrictions on coefficients or signs of
frequencies. Time and position are real numbers in radians. -/
def wave (S : Finset ℤ) (c : ℤ → ℂ) (t x : ℝ) : ℂ :=
  ∑ j ∈ S, c j * Complex.exp (-((j : ℂ)^2) * t * I) *
    Complex.exp ((j : ℂ) * x * I)

theorem wave_cont (S : Finset ℤ) (c : ℤ → ℂ) (t : ℝ) :
    Continuous (wave S c t) := by
  unfold wave
  fun_prop

theorem wave_periodic (S : Finset ℤ) (c : ℤ → ℂ) (t : ℝ) :
    Function.Periodic (wave S c t) lap := by
  intro x
  apply Finset.sum_congr rfl
  intro j _
  congr 1
  apply Complex.exp_eq_exp_iff_exists_int.mpr
  refine ⟨j, ?_⟩
  unfold lap
  push_cast
  ring

/-- Special times give equality of actual complex phase factors. -/
theorem mode_revival (m j : ℤ) (x : ℝ) :
    Complex.exp (-((j : ℂ)^2) * ((m : ℝ) * π : ℝ) * I) *
    Complex.exp ((j : ℂ) * x * I) =
    Complex.exp ((j : ℂ) * ((x - m * π : ℝ) : ℂ) * I) := by
  obtain ⟨q, hq⟩ : ∃ q : ℤ, j*j - j = 2*q := by
    refine ⟨(j*j-j) / 2, ?_⟩
    have := squareParity j
    omega
  have he : (j : ℂ)^2 = j + 2*(q : ℂ) := by
    have h := congrArg (fun u : ℤ => (u : ℂ)) hq
    push_cast at h
    rw [sq, sub_eq_iff_eq_add'.mp h]
  rw [← Complex.exp_add]
  apply Complex.exp_eq_exp_iff_exists_int.mpr
  refine ⟨-m*q, ?_⟩
  push_cast
  rw [he]
  ring

theorem wave_revival (S : Finset ℤ) (c : ℤ → ℂ) (m : ℤ) :
    wave S c (m * π) = fun x => wave S c 0 (x - m * π) := by
  funext x
  apply Finset.sum_congr rfl
  intro j _
  rw [mul_assoc, mode_revival]
  simp

theorem even_revival (S : Finset ℤ) (c : ℤ → ℂ) (k : ℤ) :
    wave S c (((2*k : ℤ) : ℝ) * π) = wave S c 0 := by
  rw [wave_revival]
  funext x
  have e : ((2*k : ℤ) : ℝ) * π = (k : ℝ) * lap := by
    unfold lap
    push_cast
    ring
  rw [e]
  exact ((wave_periodic S c 0).int_mul k).sub_eq x

theorem odd_revival (S : Finset ℤ) (c : ℤ → ℂ) (k : ℤ) :
    wave S c (((2*k+1 : ℤ) : ℝ) * π) = fun x => wave S c 0 (x - π) := by
  rw [wave_revival]
  funext x
  have e : x - ((2*k+1 : ℤ) : ℝ) * π = (x - π) - (k : ℝ) * lap := by
    unfold lap
    push_cast
    ring
  rw [e]
  exact ((wave_periodic S c 0).int_mul k).sub_eq (x - π)

theorem revival_winding (S : Finset ℤ) (c : ℤ → ℂ) (m n : ℤ) :
    HasWinding (wave S c (m * π)) n ↔ HasWinding (wave S c 0) n := by
  rw [wave_revival]
  exact shift_iff _

theorem revival_nonzero (S : Finset ℤ) (c : ℤ → ℂ) (m : ℤ) :
    (∀ x, wave S c (m * π) x ≠ 0) ↔ ∀ x, wave S c 0 x ≠ 0 := by
  rw [wave_revival]
  constructor
  · intro h x
    simpa using h (x + m * π)
  · exact fun h x => h (x - m * π)

theorem revival_unique (S : Finset ℤ) (c : ℤ → ℂ) (m : ℤ)
    (h : ∀ x, wave S c 0 x ≠ 0) :
    ∃! n : ℤ, HasWinding (wave S c 0) n ∧ HasWinding (wave S c (m * π)) n := by
  obtain ⟨n, hw⟩ := exists_winding (wave_cont S c 0) (wave_periodic S c 0) h
  exact ⟨n, ⟨hw, (revival_winding S c m n).mpr hw⟩, fun _ hk => hk.1.unique hw⟩

/-- The actual set of attainable readings, for a fixed K and time t. -/
def band (K : ℕ) : Finset ℤ := Finset.Icc (-(K : ℤ)) (K : ℤ)
def outcomes (K : ℕ) (t : ℝ) : Set ℤ :=
  {n | ∃ c : ℤ → ℂ, HasWinding (wave (band K) c 0) 0 ∧ HasWinding (wave (band K) c t) n}

theorem constant_reading (K : ℕ) (t : ℝ) :
    HasWinding (wave (band K) (fun j => if j = 0 then 1 else 0) t) 0 := by
  refine ⟨wave_periodic _ _ _, fun _ => 0, continuous_const, ?_, by simp⟩
  intro x
  have hz : (0 : ℤ) ∈ band K := by simp [band]
  simp [wave, ite_mul, hz]

theorem zero_attainable (K : ℕ) (t : ℝ) : 0 ∈ outcomes K t :=
  ⟨_, constant_reading K 0, constant_reading K t⟩

/-- Exact exceptional-time branch of Study 677. Includes K = 0 and all m,
including negative integers. There is no assumption about intermediate times. -/
theorem outcomes_at_revived_times (K : ℕ) (m : ℤ) :
    outcomes K (m * π) = {0} := by
  ext n
  constructor
  · rintro ⟨c, h0, hn⟩
    exact ((revival_winding _ _ m n).mp hn).unique h0
  · intro hn
    change n = 0 at hn
    rw [hn]
    exact zero_attainable _ _

/-- Orientation test. A pure positive frequency counts positively, and
a negative frequency counts negatively. -/
theorem mode_winding (j : ℤ) :
    HasWinding (fun x : ℝ => Complex.exp ((j : ℂ) * x * I)) j := by
  refine ⟨?_, fun x => (j : ℂ) * x * I, by fun_prop, fun _ => rfl, ?_⟩
  · intro x
    apply Complex.exp_eq_exp_iff_exists_int.mpr
    refine ⟨j, ?_⟩
    unfold lap
    push_cast
    ring
  · unfold lap turn
    push_cast
    ring

#print axioms squareParity
#print axioms turn_ne
#print axioms HasWinding.nonzero
#print axioms exists_winding
#print axioms log_difference
#print axioms HasWinding.unique
#print axioms unique_winding
#print axioms HasWinding.shift
#print axioms shift_iff
#print axioms wave_cont
#print axioms wave_periodic
#print axioms mode_revival
#print axioms wave_revival
#print axioms even_revival
#print axioms odd_revival
#print axioms revival_winding
#print axioms revival_nonzero
#print axioms revival_unique
#print axioms constant_reading
#print axioms zero_attainable
#print axioms outcomes_at_revived_times
#print axioms mode_winding
end Study677
end
