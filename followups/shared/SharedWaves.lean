import SharedBuild

noncomputable section
open Real Study677
open Complex (I)
open scoped Classical ComplexConjugate Topology
namespace Shared

/-- Explicit launch and readout, with a single signed band. -/
def readout (K : ℕ) (c : ℤ → ℂ) (t x : ℝ) : ℂ :=
  ∑ j ∈ Finset.Icc (-(K:ℤ)) (K:ℤ),
    c j * Complex.exp (-((j:ℂ)^2) * t * I) * Complex.exp ((j:ℂ)*x*I)

def launch (K : ℕ) (c : ℤ → ℂ) (x : ℝ) : ℂ :=
  ∑ j ∈ Finset.Icc (-(K:ℤ)) (K:ℤ), c j * Complex.exp ((j:ℂ)*x*I)

theorem launch_eq (K : ℕ) (c : ℤ → ℂ) : launch K c = wave (band K) c 0 := by
  funext x
  simp [launch,wave,band]

theorem readout_eq (K : ℕ) (c : ℤ → ℂ) (t : ℝ) :
    readout K c t = wave (band K) c t := rfl

/-- There is one finite family, one pointwise brightness and one signed
spectrum. They are fixed outside the quantifier over the target n.
Both measurements are made before evolution. -/
def SharedRange (N : ℕ) (t : ℝ) : Prop :=
  ∃ (K : ℕ) (F : Finset (ℤ → ℂ)) (brightness : ℝ → ℝ) (power : ℤ → ℝ),
    (∀ c ∈ F,
      (∀ j : ℤ, j < -(K:ℤ) ∨ (K:ℤ) < j → c j = 0) ∧
      Reads (launch K c) 0 ∧
      (∀ x : ℝ, ‖launch K c x‖^2 = brightness x) ∧
      (∀ j : ℤ, ‖c j‖^2 = power j) ∧
      (∃! n : ℤ, Reads (readout K c t) n)) ∧
    (∀ n : ℤ, -(N:ℤ) ≤ n → n ≤ (N:ℤ) → ∃ c ∈ F, Reads (readout K c t) n)

theorem packet_range (N : ℕ) {t : ℝ} {d : ℕ} (hd : 0 < d) (hw : 2*N ≤ d)
    (hg : ¬returns t (d^3)) : SharedRange N t := by
  obtain ⟨A,hA,hcard⟩ := Finset.exists_subset_card_eq
    (show N ≤ (sites d).card by rw [size_sites hd]; omega)
  obtain ⟨P,ht,hp⟩ := construct hd hg hA (sites d) (Finset.Subset.refl _) 0
  obtain ⟨e,_,he⟩ := common_e hd hp
  let Q := shift P (-(N:ℤ))
  have hq : Q.localTags 0 := shift_tags _ _ ht
  obtain ⟨K,hK⟩ := Q.bounded
  let c := fun S => Q.coeff S e
  let F := (sites d).powerset.image c
  have raw (S : Finset ℂ) (u : ℝ) : wave (band K) (c S) u = Q.field S e u :=
    field_eq _ _ hK _ _ _
  have start (S : Finset ℂ) : launch K (c S) = Q.field S e 0 :=
    (launch_eq _ _).trans (raw S 0)
  have final (S : Finset ℂ) (hs : S ⊆ sites d) :
      Reads (readout K (c S) t) (-(N:ℤ)+(S.card:ℤ)) := by
    rw [readout_eq,reads_iff (wave_periodic _ _ _) _,raw]
    exact shift_winding _ _ _ _ _ (he S hs).2
  refine ⟨K,F,fun x => ‖P.field ∅ e 0 x‖^2,fun j => ‖c ∅ j‖^2,?_,?_⟩
  · intro f hf
    obtain ⟨S,hs,rfl⟩ := Finset.mem_image.mp hf
    have hs' := Finset.mem_powerset.mp hs
    refine ⟨?_,?_,?_,?_,?_⟩
    · intro j hj
      exact outside _ _ hK S e j (by rw [band,Finset.mem_Icc]; omega)
    · rw [launch_eq,reads_iff (wave_periodic _ _ _) _,raw]
      have h := shift_winding P (-(N:ℤ)) S e 0 (he S hs').1
      simpa only [hcard,neg_add_cancel] using h
    · intro x
      rw [start]
      unfold Q
      rw [shift_brightness,hp.bright]
    · intro j
      exact congrArg (fun v : ℝ => v ^ 2) (coeff_fixed Q hq S e j)
    · refine ⟨_,final S hs',?_⟩
      intro n hn
      have hh := final S hs'
      rw [readout_eq,reads_iff (wave_periodic _ _ _) _] at hn hh
      exact hn.unique hh
  · intro n lo hi
    obtain ⟨S,hS,hsize⟩ := Finset.exists_subset_card_eq
      (show (n+N).toNat ≤ (sites d).card by rw [size_sites hd]; omega)
    refine ⟨c S,Finset.mem_image.mpr ⟨S,Finset.mem_powerset.mpr hS,rfl⟩,?_⟩
    have h := final S hS
    rwa [show -(N:ℤ)+(S.card:ℤ) = n by omega] at h

/-- At each nonreturn clock the whole interval has a common observation. -/
theorem shared_waves (t : ℝ) (ht : ∀ m : ℤ, t ≠ m * π) (N : ℕ) :
    SharedRange N t := by
  obtain ⟨d,hd,hw,hg⟩ := grid_size ht N
  exact packet_range N hd hw hg

theorem only_zero (K : ℕ) (c : ℤ → ℂ) (m : ℤ) (h : Reads (launch K c) 0) (n : ℤ) :
    Reads (readout K c (m * π)) n ↔ n = 0 := by
  rw [launch_eq,reads_iff (wave_periodic _ _ _) _] at h
  rw [readout_eq,reads_iff (wave_periodic _ _ _) _,revival_winding]
  exact ⟨fun hn => hn.unique h,fun e => e.symm ▸ h⟩

theorem clock_iff (N : ℕ) (hN : 0 < N) (t : ℝ) :
    SharedRange N t ↔ ∀ m : ℤ, t ≠ m * π := by
  constructor
  · rintro ⟨K,F,_,_,h,reach⟩ m rfl
    obtain ⟨c,hc,h1⟩ := reach 1 (by omega) (by omega)
    exact one_ne_zero ((only_zero K c m (h c hc).2.1 1).mp h1)
  · exact fun ht => shared_waves t ht N

theorem half_pi (N : ℕ) : SharedRange N (π/2) := by
  refine shared_waves _ ?_ _
  intro m h
  have hh := Real.sin_int_mul_pi m
  rw [← h,Real.sin_pi_div_two] at hh
  exact one_ne_zero hh

theorem no_pi : ¬ SharedRange 1 π := by
  intro h
  exact (clock_iff 1 (by decide) π).mp h 1 (by simp)


/-- Single-valued readout of any one coefficient vector. -/
theorem deterministic {K : ℕ} {c : ℤ → ℂ} {t : ℝ} {j k : ℤ}
    (hj : Reads (readout K c t) j) (hk : Reads (readout K c t) k) : j = k := by
  rw [readout_eq,reads_iff (wave_periodic _ _ _) _] at hj hk
  exact hj.unique hk

/-- Even a rule with access to the whole brightness function and the
entire indexed spectrum fails on a pair at the same wait and band. -/
theorem no_predictor (t : ℝ) (ht : ∀ m : ℤ, t ≠ m * π)
    (rule : ℕ → (ℝ → ℝ) → (ℤ → ℝ) → ℤ) :
    ∃ K c n, Reads (launch K c) 0 ∧ Reads (readout K c t) n ∧
      rule K (fun x => ‖launch K c x‖^2) (fun j => ‖c j‖^2) ≠ n := by
  obtain ⟨K,F,B,P,h,r⟩ := shared_waves t ht 1
  have take (n : ℤ) (lo : -1 ≤ n) (hi : n ≤ 1) (bad : rule K B P ≠ n) :
      ∃ c, Reads (launch K c) 0 ∧ Reads (readout K c t) n ∧
        rule K (fun x => ‖launch K c x‖^2) (fun j => ‖c j‖^2) ≠ n := by
    obtain ⟨c,hc,hr⟩ := r n (by simpa using lo) (by simpa using hi)
    obtain ⟨_,hl,hb,hp,_⟩ := h c hc
    exact ⟨c,hl,hr,by rw [funext hb,funext hp]; exact bad⟩
  by_cases hz : rule K B P = 0
  · obtain ⟨c,hc⟩ := take 1 (by decide) le_rfl (by omega)
    exact ⟨K,c,1,hc⟩
  · obtain ⟨c,hc⟩ := take 0 (by decide) (by decide) hz
    exact ⟨K,c,0,hc⟩

theorem zero_range (t : ℝ) : SharedRange 0 t := by
  let c : ℤ → ℂ := fun j => if j = 0 then 1 else 0
  have h (u : ℝ) : Reads (readout 0 c u) 0 :=
    (reads_iff (wave_periodic _ _ _) _).mpr (constant_reading 0 u)
  refine ⟨0,{c},fun x => ‖launch 0 c x‖^2,fun j => ‖c j‖^2,?_,?_⟩
  · intro f hf
    have eq := Finset.mem_singleton.mp hf
    subst f
    refine ⟨?_,?_,fun _ => rfl,fun _ => rfl,⟨0,h t,fun _ hh => deterministic hh (h t)⟩⟩
    · intro j hj
      exact if_neg (by omega)
    · rw [launch_eq];exact h 0
  · intro n lo hi
    have hn : n = 0 := by omega
    exact ⟨c,Finset.mem_singleton_self _,hn.symm ▸ h t⟩

#print Reads
#print launch
#print readout
#print SharedRange
#check shared_waves
#check only_zero
#check clock_iff
#check no_predictor

#print axioms launch_eq
#print axioms readout_eq
#print axioms packet_range
#print axioms shared_waves
#print axioms only_zero
#print axioms clock_iff
#print axioms half_pi
#print axioms no_pi
#print axioms deterministic
#print axioms no_predictor
#print axioms zero_range
end Shared
end
