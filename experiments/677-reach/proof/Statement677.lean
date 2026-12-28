import Range677

/- Inspection layer. No definitions from the proof implementation occur in
   the main statement except the independent readout immediately below. -/
noncomputable section
open Real
open Complex (I)
namespace Study677

/-- Read at one lap by a continuous unwrapped logarithm, explicitly excluding zeros. -/
def Reads (f : ℝ → ℂ) (n : ℤ) : Prop :=
  (∀ x, f x ≠ 0) ∧ ∃ L : ℝ → ℂ, Continuous L ∧ (∀ x, Complex.exp (L x) = f x) ∧
    L (2*π) - L 0 = (n : ℂ) * (2 * (π : ℂ) * I)

theorem reads_iff {f : ℝ → ℂ} (hp : Function.Periodic f lap) (n : ℤ) :
    Reads f n ↔ HasWinding f n := by
  constructor
  · rintro ⟨_,L,hl,el,il⟩
    exact ⟨hp,L,hl,el,sub_eq_iff_eq_add'.mp il⟩
  · intro h
    refine ⟨h.nonzero,?_⟩
    obtain ⟨_,L,hl,el,il⟩ := h
    exact ⟨L,hl,el,sub_eq_iff_eq_add'.mpr il⟩

open scoped Classical in
theorem study677 (K : ℕ) (t : ℝ) (n : ℤ) :
    (∃ c : ℤ → ℂ,
      Reads (fun x : ℝ => ∑ j ∈ Finset.Icc (-(K:ℤ)) (K:ℤ),
        c j * Complex.exp ((j:ℂ)*x*I)) 0 ∧
      Reads (fun x : ℝ => ∑ j ∈ Finset.Icc (-(K:ℤ)) (K:ℤ),
        c j * Complex.exp (-((j:ℂ)^2) * t * I) * Complex.exp ((j:ℂ)*x*I)) n) ↔
    if ∃ m : ℤ, t = m * π then n = 0 else -(K:ℤ) ≤ n ∧ n ≤ (K:ℤ) := by
  have eq (c : ℤ → ℂ) :
      (fun x : ℝ => ∑ j ∈ Finset.Icc (-(K:ℤ)) (K:ℤ),
        c j * Complex.exp ((j:ℂ)*x*I)) = wave (band K) c 0 := by
    funext x
    simp [wave,band]
  conv_lhs =>
    arg 1
    ext c
    lhs
    rw [eq c]
  change (∃ c, Reads (wave (band K) c 0) 0 ∧ Reads (wave (band K) c t) n) ↔ _
  simp_rw [reads_iff (wave_periodic _ _ _)]
  change n ∈ outcomes K t ↔ _
  rw [full_range]
  split <;> rfl

/-- The readout cannot assign a winding to the identically zero wave. -/
theorem zero_rejected (n : ℤ) : ¬ Reads (fun _ => 0) n :=
  fun h => h.1 0 rfl

/-- Sign convention check by uniqueness. -/
theorem sign_check : ¬ HasWinding (fun x : ℝ => Complex.exp (-↑x * I)) 1 := by
  have hm : HasWinding (fun x : ℝ => Complex.exp (-↑x * I)) (-1) := by
    simpa using mode_winding (-1)
  intro h
  have := h.unique hm
  omega

/-- A half-lap is a true obstruction even when the band includes +1. -/
theorem pi_obstruction : (1 : ℤ) ∉ outcomes 1 π := by
  have h : outcomes 1 π = {0} := by simpa using outcomes_at_revived_times 1 1
  simp [h]

/-- Stress the smallest positive band at an actual nonreturn. -/
theorem one_possible : (1 : ℤ) ∈ outcomes 1 (π/2) := by
  apply attainable _ (by norm_num)
  intro m h
  have he := Real.sin_int_mul_pi m
  rw [← h, Real.sin_pi_div_two] at he
  exact one_ne_zero he

#print Reads
#check study677
#print axioms reads_iff
#print axioms study677
#print axioms zero_rejected
#print axioms sign_check
#print axioms pi_obstruction
#print axioms one_possible
end Study677
end
