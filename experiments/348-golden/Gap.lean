import Std

/- The integer part of study 348. The pair (n,m) ranges over the entire
   cone n ≥ m ≥ 0 with n positive. No nearest-integer assumption is used.
   Identifying m from an angle and analyzing the two readings are separate
   steps in PLAN.md. -/
namespace Golden

def term (h : Nat) : Nat → Nat
  | 0 => 0
  | 1 => 1
  | i+2 => h * term h (i+1) + term h i

def Consecutive (h n m : Nat) : Prop :=
  ∃ i, n = term h (i+1) ∧ m = term h i

-- Add the two truncated differences to obtain the absolute difference.
def K (h n m : Nat) : Nat :=
  (m*m + h*m*n - n*n) + (n*n - (m*m + h*m*n))

def B (h : Nat) : Nat := if h = 1 then 4 else min h 4

private theorem bounds {h : Nat} (hh : 1 ≤ h) : 2 ≤ B h ∧ B h ≤ 4 := by
  unfold B
  split <;> omega

private theorem recurrence (h i : Nat) :
    term h (i+2) = h * term h (i+1) + term h i := by
  rw [term]

theorem advance (h n m : Nat) : K h (h*n + m) n = K h n m := by
  have cross : m * (h*n) = h*m*n := by
    rw [← Nat.mul_assoc, Nat.mul_comm m h]
  have tail : m * (h*n + m) = m*m + h*m*n := by
    rw [Nat.mul_add, cross, Nat.add_comm]
  have square : (h*n + m) * (h*n + m) = h*n*(h*n + m) + (m*m + h*m*n) := by
    rw [Nat.add_mul, tail]
  unfold K
  rw [square]
  omega

theorem consecutive_value (h i : Nat) : K h (term h (i+1)) (term h i) = 1 := by
  induction i with
  | zero => simp [term, K]
  | succ i ih =>
    change K h (term h (i+2)) (term h (i+1)) = 1
    rw [recurrence, advance, ih]

-- The two ways the predecessor (m, n−hm) can leave the cone.
private theorem product_bound {a b : Nat} (ha : 1 ≤ a) (hb : 1 ≤ b) :
    a + b ≤ a*b + 1 := by
  have expand : a*b = (a-1+1)*(b-1+1) := by
    rw [Nat.sub_add_cancel ha, Nat.sub_add_cancel hb]
  rw [expand, Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul]
  omega

private theorem below {h n m : Nat} (hn : 1 ≤ n) (hm : m ≤ n) (hp : 1 ≤ m)
    (lo : n < h*m) : B h ≤ K h n m := by
  have different : h ≠ 1 := by
    intro e
    rw [e, Nat.one_mul] at lo
    omega
  have first : h ≤ h*m := by simpa using Nat.mul_le_mul_left h hp
  have second : 1 ≤ m*m := Nat.mul_le_mul hp hp
  have third := product_bound (a := n) (b := h*m-n) hn (by omega)
  have expand : h*m*n = n*n + n*(h*m-n) := by
    rw [← Nat.mul_add, show n + (h*m-n) = h*m by omega, Nat.mul_comm]
  unfold K B
  rw [if_neg different, expand]
  omega

private theorem above {h n m : Nat} (hh : 1 ≤ h) (hp : 1 ≤ m)
    (hi : h*m + m < n) : B h ≤ K h n m := by
  have first : m ≤ h*m := by simpa using Nat.mul_le_mul_right m hh
  have second : (m+m+1)*(m+1) ≤ n*(n-h*m) :=
    Nat.mul_le_mul (by omega) (by omega)
  have expand : n*n = h*m*n + n*(n-h*m) := by
    rw [Nat.mul_comm (h*m) n, ← Nat.mul_add, show h*m + (n-h*m) = n by omega]
  simp only [Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul] at second
  have limit := (bounds hh).2
  unfold K
  rw [expand]
  omega

-- A predecessor in the cone has smaller sum. This also covers h=1,
-- where the step from (1,1) to (1,0) leaves the first entry unchanged.
private theorem descend {h : Nat} (hh : 1 ≤ h) (fuel : Nat) :
    ∀ n m, 1 ≤ n → m ≤ n → n + m ≤ fuel → Consecutive h n m ∨ B h ≤ K h n m := by
  induction fuel with
  | zero =>
    intro n m hn hm size
    omega
  | succ fuel ih =>
    intro n m hn hm size
    by_cases empty : m = 0
    · subst m
      by_cases one : n = 1
      · subst n
        exact Or.inl ⟨0, rfl, rfl⟩
      · right
        have two : 2 ≤ n := by omega
        have square : 4 ≤ n*n := Nat.mul_le_mul two two
        have limit := (bounds hh).2
        simp only [K, Nat.zero_mul, Nat.mul_zero, Nat.zero_add]
        omega
    have hp : 1 ≤ m := by omega
    by_cases lo : n < h*m
    · exact Or.inr (below hn hm hp lo)
    by_cases hi : h*m + m < n
    · exact Or.inr (above hh hp hi)
    have first : m ≤ h*m := by simpa using Nat.mul_le_mul_right m hh
    have restore : h*m + (n-h*m) = n := by omega
    rcases ih m (n-h*m) hp (by omega) (by omega) with pair | large
    · obtain ⟨i, a, b⟩ := pair
      left
      refine ⟨i+1, ?_, a⟩
      rw [recurrence, ← a, ← b, restore]
    · right
      have same := advance h m (n-h*m)
      rw [restore] at same
      rw [same]
      exact large

theorem gap {h n m : Nat} (hh : 1 ≤ h) (hn : 1 ≤ n) (hm : m ≤ n)
    (off : ¬ Consecutive h n m) : B h ≤ K h n m :=
  (descend hh (n+m) n m hn hm (Nat.le_refl _)).resolve_left off

theorem one_iff {h n m : Nat} (hh : 1 ≤ h) (hn : 1 ≤ n) (hm : m ≤ n) :
    K h n m = 1 ↔ Consecutive h n m := by
  constructor
  · intro one
    rcases descend hh (n+m) n m hn hm (Nat.le_refl _) with pair | large
    · exact pair
    · have lower := (bounds hh).1
      omega
  · rintro ⟨i, rfl, rfl⟩
    exact consecutive_value h i

-- Both boundary values occur at arbitrarily large first entries.
theorem sharp {h : Nat} (hh : 1 ≤ h) (value : Nat) (which : value = 1 ∨ value = B h)
    (limit : Nat) : ∃ n m, 1 ≤ n ∧ m ≤ n ∧ limit ≤ n ∧ K h n m = value := by
  induction limit with
  | zero =>
    rcases which with rfl | rfl
    · exact ⟨1, 0, by decide, by decide, by decide, by simp [K]⟩
    · by_cases four : B h = 4
      · exact ⟨2, 0, by decide, by decide, by decide, by rw [four]; simp [K]⟩
      · refine ⟨1, 1, by decide, by decide, by decide, ?_⟩
        have h1 : h ≠ 1 := by
          intro eq
          exact four (by simp [B, eq])
        simp only [B, if_neg h1] at four ⊢
        simp only [K, Nat.mul_one]
        omega
  | succ limit ih =>
    obtain ⟨n, m, hn, hm, size, same⟩ := ih
    have a : n ≤ h*n := by simpa using Nat.mul_le_mul_right n hh
    have b : h*n+m ≤ h*(h*n+m) := by simpa using Nat.mul_le_mul_right (h*n+m) hh
    refine ⟨h*(h*n+m)+n, h*n+m, by omega, by omega, by omega, ?_⟩
    rw [advance, advance, same]

#print axioms gap
#print axioms one_iff
#print axioms sharp

end Golden
