import Std

/- The first difference on the two 27-slot rings.
   Word counts use starts. The cubic expansion uses delays from each end.
   Each ordered triple contributes one occurrence of its degree. -/
namespace Seven

def markX : List Nat := [0, 1, 6, 10, 12, 19]
def markY : List Nat := [0, 6, 7, 12, 16, 25]

def bit (marks : List Nat) (i : Nat) : Bool :=
  marks.contains (i % 27)

def word (marks : List Nat) (t i : Nat) : List Bool :=
  (List.range t).map (fun j => bit marks (i + j))

def words (marks : List Nat) (t : Nat) : List (List Bool) :=
  (List.range 27).map (word marks t)

def delays (marks : List Nat) (t i : Nat) : List Nat :=
  (List.range t).filter (fun j => bit marks (i + 27 - j))

def exponents (marks : List Nat) (t : Nat) : List Nat :=
  (List.range 27).flatMap fun i =>
    let taps := delays marks t i
    taps.flatMap fun a => taps.flatMap fun b => taps.map fun c => a+b+c

-- Structural recursion makes the short finite comparisons kernel-reducible.
def put (key : α → Nat) (x : α) : List α → List α
  | [] => [x]
  | y::ys => if key x ≤ key y then x::y::ys else y::put key x ys

def ordered (key : α → Nat) : List α → List α
  | [] => []
  | x::xs => put key x (ordered key xs)

theorem put_perm (key : α → Nat) (x : α) (l : List α) :
    (put key x l).Perm (x::l) := by
  induction l with
  | nil => exact .refl _
  | cons y ys ih =>
    simp only [put]
    split
    · exact .refl _
    · exact (ih.cons y).trans (.swap _ _ _)

theorem ordered_perm (key : α → Nat) (l : List α) :
    (ordered key l).Perm l := by
  induction l with
  | nil => exact .refl _
  | cons x xs ih => exact (put_perm _ _ _).trans (ih.cons x)

theorem perm_sorted {x y : List α} (key : α → Nat)
    (h : ordered key x = ordered key y) : x.Perm y := by
  have hx := (ordered_perm key x).symm
  rw [h] at hx
  exact hx.trans (ordered_perm key y)

def encode : List Bool → Nat
  | [] => 0
  | b::bs => (if b then 1 else 0) + 2*encode bs

set_option maxHeartbeats 2000000
set_option maxRecDepth 4000

theorem words_six (t : Nat) (h : t ≤ 6) :
    (words markX t).Perm (words markY t) := by
  have hh : t=0 ∨ t=1 ∨ t=2 ∨ t=3 ∨ t=4 ∨ t=5 ∨ t=6 := by omega
  rcases hh with rfl|rfl|rfl|rfl|rfl|rfl|rfl <;> apply perm_sorted encode <;> decide +kernel

theorem equal_word_counts (t : Nat) (h : t ≤ 6) (v : List Bool) :
    (words markX t).count v = (words markY t).count v :=
  (words_six t h).count_eq v

def witness : List Bool := [true, false, false, false, true, false, true]

theorem words_seven :
    (words markX 7).count witness = 1 ∧ (words markY 7).count witness = 0 := by
  decide +kernel

theorem exponents_six (t : Nat) (h : t ≤ 6) :
    (exponents markX t).Perm (exponents markY t) := by
  have hh : t=0 ∨ t=1 ∨ t=2 ∨ t=3 ∨ t=4 ∨ t=5 ∨ t=6 := by omega
  rcases hh with rfl|rfl|rfl|rfl|rfl|rfl|rfl <;> apply perm_sorted id <;> decide +kernel

theorem exponents_seven :
    (exponents markX 7).Perm (exponents markY 7 ++ [8, 8, 8, 8, 8, 8]) := by
  apply perm_sorted id
  decide +kernel

def total (weight : Nat → Int) : List Nat → Int
  | [] => 0
  | x::xs => weight x + total weight xs

theorem total_perm (weight : Nat → Int) {a b : List Nat} (p : a.Perm b) :
    total weight a = total weight b := by
  induction p with
  | nil => rfl
  | cons _ _ ih => simp only [total, ih]
  | swap _ _ _ => simp only [total]; omega
  | trans _ _ ih jh => exact ih.trans jh

theorem total_append (weight : Nat → Int) (a b : List Nat) :
    total weight (a ++ b) = total weight a + total weight b := by
  induction a with
  | nil => simp [total]
  | cons _ _ ih => simp [total, ih, Int.add_assoc]

theorem weighted_six (weight : Nat → Int) (t : Nat) (h : t ≤ 6) :
    total weight (exponents markX t) = total weight (exponents markY t) :=
  total_perm weight (exponents_six t h)

theorem weighted_seven (weight : Nat → Int) :
    total weight (exponents markX 7) = total weight (exponents markY 7) + 6 * weight 8 := by
  rw [total_perm weight exponents_seven, total_append]
  simp only [total]
  omega

theorem polynomial_seven (r : Int) :
    total (fun d => r^d) (exponents markX 7) =
    total (fun d => r^d) (exponents markY 7) + 6 * r^8 :=
  weighted_seven (fun d => r^d)

end Seven
