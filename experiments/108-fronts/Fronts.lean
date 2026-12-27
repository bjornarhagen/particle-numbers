import Std

/- A local rule can use both endpoints for the first time only through its
   final outer inputs. Indices refer to the leftmost entry of the initial
   window. All Boolean functions and all positive radii are allowed. -/
namespace Fronts

abbrev Gate := Bool → Bool → Bool → Bool
abbrev Row := Nat → Bool

def run (f : Gate) (x : Row) : Nat → Nat → Bool
  | 0, i => x i
  | t+1, i => f (run f x t i) (run f x t (i+1)) (run f x t (i+2))

theorem local_window (f : Gate) {x y : Row} (t i : Nat)
    (h : ∀ k, i ≤ k → k ≤ i + 2*t → x k = y k) :
    run f x t i = run f y t i := by
  induction t generalizing i with
  | zero => exact h i (by omega) (by omega)
  | succ t ih =>
    simp only [run]
    rw [ih i (fun k a b => h k a (by omega)),
        ih (i+1) (fun k a b => h k (by omega) (by omega)),
        ih (i+2) (fun k a b => h k (by omega) (by omega))]

-- The leftmost argument here corresponds to the fastest path from the left.
theorem lost_left (f : Gate) {x y : Row} (t h i : Nat)
    (same : ∀ k, i < k → x k = y k) (lost : run f x t i = run f y t i) :
    run f x (t+h) i = run f y (t+h) i := by
  induction h with
  | zero => exact lost
  | succ h ih =>
    rw [show t + h.succ = (t+h)+1 by omega]
    simp only [run]
    rw [ih, local_window f (x:=x) (y:=y) (t+h) (i+1) (fun k a _ => same k (by omega)),
        local_window f (x:=x) (y:=y) (t+h) (i+2) (fun k a _ => same k (by omega))]

-- The window ending at i+2*(t+h) extends two slots left per additional step.
theorem lost_right (f : Gate) {x y : Row} (t h i : Nat)
    (same : ∀ k, k < i + 2*(t+h) → x k = y k)
    (lost : run f x t (i+2*h) = run f y t (i+2*h)) :
    run f x (t+h) i = run f y (t+h) i := by
  induction h generalizing i with
  | zero => simpa using lost
  | succ h ih =>
    have far : run f x (t+h) (i+2) = run f y (t+h) (i+2) := by
      apply ih (i+2) (fun k a => same k (by omega))
      rw [show i+2+2*h = i+2*(h+1) by omega]
      exact lost
    rw [show t + h.succ = (t+h)+1 by omega]
    simp only [run]
    rw [local_window f (x:=x) (y:=y) (t+h) i (fun k _ b => same k (by omega)),
        local_window f (x:=x) (y:=y) (t+h) (i+1) (fun k _ b => same k (by omega)), far]

def bit (x : Bool) : Int := if x then 1 else 0

def mixed (g : Bool → Bool → Int) : Int :=
  g true true - g true false - g false true + g false false

def slope (u : Bool → Bool) : Int := bit (u true) - bit (u false)

theorem two_inputs (g : Bool → Bool → Int) (l r : Bool → Bool) :
    mixed (fun a c => g (l a) (r c)) = mixed g * slope l * slope r := by
  simp only [mixed, slope]
  cases l true <;> cases l false <;> cases r true <;> cases r false <;>
    simp [bit] <;> omega

def setEnds (w : Row) (p : Nat) (a c : Bool) (i : Nat) : Bool :=
  if i = 0 then a else if i = 2*p then c else w i

def left (f : Gate) (w : Row) (t : Nat) (a : Bool) :=
  run f (setEnds w (t+1) a false) t 0

def middle (f : Gate) (w : Row) (t : Nat) :=
  run f (setEnds w (t+1) false false) t 1

def right (f : Gate) (w : Row) (t : Nat) (c : Bool) :=
  run f (setEnds w (t+1) false c) t 2

theorem final_gate (f : Gate) (w : Row) (t : Nat) (a c : Bool) :
    run f (setEnds w (t+1) a c) (t+1) 0 =
      f (left f w t a) (middle f w t) (right f w t c) := by
  have l : run f (setEnds w (t+1) a c) t 0 = left f w t a := by
    unfold left
    apply local_window
    intro k _ h
    simp [setEnds, show k ≠ 2*(t+1) by omega]
  have m : run f (setEnds w (t+1) a c) t 1 = middle f w t := by
    unfold middle
    apply local_window
    intro k lo h
    simp [setEnds, show k ≠ 0 by omega, show k ≠ 2*(t+1) by omega]
  have r : run f (setEnds w (t+1) a c) t 2 = right f w t c := by
    unfold right
    apply local_window
    intro k lo _
    simp [setEnds, show k ≠ 0 by omega]
  rw [run, l, m, r]

theorem endpoint_interaction (f : Gate) (w : Row) (t : Nat) :
    mixed (fun a c => bit (run f (setEnds w (t+1) a c) (t+1) 0)) =
      mixed (fun a c => bit (f a (middle f w t) c)) *
        slope (left f w t) * slope (right f w t) := by
  simp only [final_gate]
  exact two_inputs (fun a c => bit (f a (middle f w t) c)) (left f w t) (right f w t)

/- Independent finite calculation on the 27-slot sparse rings. An arbitrary
   integer readout on all seven bits is allowed. Append the four exceptions
   of opposite sign to each word list and exhibit a permutation. -/
abbrev Word := List Bool

def ringWords (marks : List Nat) : List Word :=
  (List.range 27).map fun i =>
    (List.range 7).map (fun k => marks.contains ((i+k)%27))

def xWords := ringWords [0,1,6,10,12,19]
def yWords := ringWords [0,6,7,12,16,25]

def probe (a b c : Bool) : Word := [a,false,false,false,b,false,c]
def oddWords := [probe true true true, probe true false false,
                 probe false true false, probe false false true]
def evenWords := [probe false false false, probe true true false,
                  probe true false true, probe false true true]

-- A computational permutation witness, as in experiment 102.
def encode : Word → Nat
  | [] => 0
  | x::xs => (if x then 1 else 0) + 2*encode xs

def insertWord (x : Word) : List Word → List Word
  | [] => [x]
  | y::ys => if encode x ≤ encode y then x::y::ys else y::insertWord x ys

def ordered : List Word → List Word
  | [] => []
  | x::xs => insertWord x (ordered xs)

theorem inserted (x : Word) (xs : List Word) :
    (insertWord x xs).Perm (x::xs) := by
  induction xs with
  | nil => exact .refl _
  | cons y ys ih =>
    simp only [insertWord]
    split
    · exact .refl _
    · exact (ih.cons y).trans (.swap _ _ _)

theorem sorted (xs : List Word) : (ordered xs).Perm xs := by
  induction xs with
  | nil => exact .refl _
  | cons x xs ih => exact (inserted _ _).trans (ih.cons x)

set_option maxHeartbeats 2000000
set_option maxRecDepth 4000

theorem eight_words : (xWords ++ evenWords).Perm (yWords ++ oddWords) := by
  have h : ordered (xWords ++ evenWords) = ordered (yWords ++ oddWords) := by
    decide +kernel
  have p := (sorted (xWords ++ evenWords)).symm
  rw [h] at p
  exact p.trans (sorted _)

def total (g : Word → Int) : List Word → Int
  | [] => 0
  | x::xs => g x + total g xs

theorem total_perm (g : Word → Int) {a b : List Word} (p : a.Perm b) :
    total g a = total g b := by
  induction p with
  | nil => rfl
  | cons _ _ ih => simp only [total, ih]
  | swap _ _ _ => simp only [total]; omega
  | trans _ _ ih jh => exact ih.trans jh

theorem total_append (g : Word → Int) (a b : List Word) :
    total g (a ++ b) = total g a + total g b := by
  induction a with
  | nil => simp [total]
  | cons _ _ ih => simp [total, ih, Int.add_assoc]

theorem sparse_response (g : Word → Int) :
    total g xWords - total g yWords =
      mixed (fun a c => g (probe a true c)) - mixed (fun a c => g (probe a false c)) := by
  have eq := total_perm g eight_words
  rw [total_append, total_append] at eq
  simp only [evenWords, oddWords, total] at eq
  simp only [mixed]
  omega

end Fronts
