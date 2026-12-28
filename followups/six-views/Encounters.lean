import Mathlib.Data.Real.Archimedean
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

noncomputable section
namespace SixViews

/- A signed track is sampled at a material coordinate, not at a clock time. -/
inductive Sign where
  | pos | neg
  deriving DecidableEq, Repr

open Sign

def val : Sign → ℤ | pos => 1 | neg => -1
def flip : Sign → Sign | pos => neg | neg => pos

structure Mark where
  sign : Sign
  center : ℝ

structure Sheet where
  mark : Mark
  i : ℝ

def guide : Sheet := ⟨⟨pos, 0⟩, 0⟩
def dataSheet (m : Mark) : Sheet := ⟨m, 1⟩

def prepare (A : List Mark) : List Sheet := guide :: A.map dataSheet

structure Point where
  dir : Sign
  start : ℝ
  z : ℝ

def sample (a : Sheet) (e : Sign) (x : ℝ) : Point :=
  let d := match e with | neg => a.mark.sign | pos => flip a.mark.sign
  ⟨d, a.mark.center + (val d : ℝ) * x / 8, 2 * a.i * x + (val e : ℝ)⟩

def face (travel right : Sign) : Sign :=
  match travel with | pos => right | neg => flip right

/-- Equality on the length-16 ring with the time window built in. -/
def meet (l r : Point) (t : ℝ) : Prop :=
  0 ≤ t ∧ t < 16 ∧
    ∃ k : ℤ, l.start + (val l.dir : ℝ) * t = r.start + 16 * (k : ℝ)

def phase (l r : Point) := (val l.dir : ℝ) * (r.start - l.start)
def arrival (l r : Point) :=
  phase l r - 16 * (⌊phase l r / 16⌋ : ℝ)

theorem meet_iff (l r : Point) (t : ℝ) :
    meet l r t ↔ t = arrival l r := by
  let d := phase l r
  have orient : (∃ k : ℤ, l.start + (val l.dir : ℝ) * t = r.start + 16 * (k : ℝ)) ↔
      ∃ k : ℤ, t = d - 16 * (k : ℝ) := by
    unfold d phase
    cases h : l.dir with
    | pos =>
      norm_num [val]
      constructor <;> rintro ⟨k, hk⟩ <;> refine ⟨-k, ?_⟩ <;> push_cast <;> linarith
    | neg =>
      norm_num [val]
      constructor <;> rintro ⟨k, hk⟩ <;> refine ⟨k, ?_⟩ <;> linarith
  unfold meet
  rw [orient]
  change _ ↔ t = d - 16 * (⌊d / 16⌋ : ℝ)
  constructor
  · rintro ⟨h₀, h₁, k, hk⟩
    have h : ⌊d / 16⌋ = k := Int.floor_eq_iff.mpr ⟨by linarith, by linarith⟩
    rw [h, hk]
  · intro ht
    exact ⟨by linarith [Int.floor_le (d / 16)],
      by linarith [Int.lt_floor_add_one (d / 16)], ⌊d / 16⌋, ht⟩

theorem one_lap (l r : Point) : ∃! t, meet l r t :=
  ⟨arrival l r, (meet_iff _ _ _).mpr rfl, fun t => (meet_iff l r t).mp⟩

structure Event where
  time : ℝ
  out : Mark

def recordAt (l r : Point) (t : ℝ) : Event :=
  ⟨t, ⟨face l.dir r.dir, ((⌊r.start⌋ % 16 : ℤ) : ℝ)⟩⟩

def hit (l r : Point) : List Event :=
  if l.z + r.z > 5 then [recordAt l r (arrival l r)] else []

theorem hit_iff (l r : Point) (e : Event) :
    e ∈ hit l r ↔ l.z + r.z > 5 ∧ meet l r e.time ∧ e = recordAt l r e.time := by
  rw [meet_iff]
  unfold hit
  split
  next h =>
    rw [List.mem_singleton]
    constructor
    · rintro rfl
      exact ⟨h, rfl, rfl⟩
    · rintro ⟨_, ht, he⟩
      rw [ht] at he
      exact he
  next h => simp [h]

theorem hit_length (l r : Point) :
    (hit l r).length = if l.z + r.z > 5 then 1 else 0 := by
  unfold hit
  split <;> rfl

/- Concatenation enumerates occurrences. Equal events at equal times are retained. -/
abbrev Layers := Point × Point

def contacts (p q : Layers) : List Event :=
  hit p.1 q.1 ++ hit p.1 q.2 ++ hit p.2 q.1 ++ hit p.2 q.2

def layers (a : Sheet) (x : ℝ) : Layers :=
  (sample a neg x, sample a pos x)

def four (x y : ℝ) (a b : Sheet) : List Event :=
  contacts (layers a x) (layers b y)

def movie (L R : List Sheet) (x y : ℝ) : List Event :=
  L.flatMap fun a => R.flatMap fun b => four x y a b

theorem movie_iff (L R : List Sheet) (x y : ℝ) (v : Event) :
    v ∈ movie L R x y ↔ ∃ a ∈ L, ∃ b ∈ R, ∃ e f : Sign,
      let l := sample a e x
      let r := sample b f y
      l.z + r.z > 5 ∧ meet l r v.time ∧ v = recordAt l r v.time := by
  simp only [movie, List.mem_flatMap]
  refine exists_congr fun a => and_congr_right fun _ =>
    exists_congr fun b => and_congr_right fun _ => ?_
  simp only [four, contacts, layers, List.mem_append, hit_iff]
  constructor
  · rintro (((h|h)|h)|h)
    · exact ⟨neg, neg, h⟩
    · exact ⟨neg, pos, h⟩
    · exact ⟨pos, neg, h⟩
    · exact ⟨pos, pos, h⟩
  · rintro ⟨e, f, h⟩
    cases e <;> cases f
    · exact Or.inr h
    · exact Or.inl (Or.inr h)
    · exact Or.inl (Or.inl (Or.inr h))
    · exact Or.inl (Or.inl (Or.inl h))

def balance (A : List Mark) : ℤ := (A.map (fun m => val m.sign)).sum
def tally (V : List Event) : ℤ := balance (V.map Event.out)

@[simp] theorem balance_nil : balance [] = 0 := rfl
@[simp] theorem balance_cons (m : Mark) (A : List Mark) :
    balance (m :: A) = val m.sign + balance A := by simp [balance]
@[simp] theorem balance_append (A B : List Mark) :
    balance (A ++ B) = balance A + balance B := by simp [balance]
@[simp] theorem tally_nil : tally [] = 0 := rfl
@[simp] theorem tally_append (V W : List Event) :
    tally (V ++ W) = tally V + tally W := by simp [tally]

def gate (z : ℝ) : ℤ := if z > 5 then 1 else 0

theorem face_value (d r : Sign) : val (face d r) = val d * val r := by
  cases d <;> cases r <;> rfl

theorem hit_value (l r : Point) :
    tally (hit l r) = gate (l.z + r.z) * (val l.dir * val r.dir) := by
  unfold hit gate
  split <;> simp [tally, recordAt, face_value]

def band (u : ℝ) : ℤ := gate (2*u-2) - 2*gate (2*u) + gate (2*u+2)

theorem val_flip (d : Sign) : val (flip d) = -val d := by cases d <;> rfl

theorem four_value (x y : ℝ) (a b : Sheet) :
    tally (four x y a b) =
      band (a.i*x + b.i*y) * val a.mark.sign * val b.mark.sign := by
  simp only [four, contacts, layers, tally_append, hit_value, sample, val_flip, show val neg = -1 from rfl, show val pos = 1 from rfl,
    Int.cast_neg, Int.cast_one, band]
  ring_nf

theorem band_zero : band 0 = 0 := by norm_num [band, gate]

theorem row_data (x y : ℝ) (a : Sheet) (B : List Mark) :
    tally ((B.map dataSheet).flatMap (four x y a)) =
      band (a.i*x+y) * val a.mark.sign * balance B := by
  induction B with
  | nil => simp
  | cons b B ih =>
    simp only [List.map_cons, List.flatMap_cons, tally_append, ih, four_value, balance_cons]
    simp only [dataSheet, one_mul]
    ring

theorem row (x y : ℝ) (a : Sheet) (B : List Mark) :
    tally ((prepare B).flatMap (four x y a)) =
      band (a.i*x) * val a.mark.sign +
      band (a.i*x+y) * val a.mark.sign * balance B := by
  unfold prepare
  rw [List.flatMap_cons, tally_append, four_value, row_data]
  simp [guide, show val pos = 1 from rfl]

theorem data_value (x y : ℝ) (A B : List Mark) :
    tally (movie (A.map dataSheet) (prepare B) x y) =
      band x * balance A + band (x+y) * balance A * balance B := by
  unfold movie
  induction A with
  | nil => simp
  | cons a A ih =>
    rw [List.map_cons, List.flatMap_cons, tally_append, ih, row, balance_cons]
    simp only [dataSheet, one_mul]
    ring

def output (A B : List Mark) (x y : ℝ) :=
  (movie (prepare A) (prepare B) x y).map Event.out

def response (x y : ℝ) (a b : ℤ) :=
  band x * a + band y * b + band (x+y) * a * b

/-- All real coordinates in the affine model. Restrict to the physical patch if needed. -/
theorem all_views (A B : List Mark) (x y : ℝ) :
    balance (output A B x y) = response x y (balance A) (balance B) := by
  change tally (movie (guide :: A.map dataSheet) (prepare B) x y) = _
  have step : ∀ a L, movie (a :: L) (prepare B) x y =
      (prepare B).flatMap (four x y a) ++ movie L (prepare B) x y :=
    fun _ _ => List.flatMap_cons
  rw [step, tally_append, row, data_value]
  simp only [response, guide, zero_mul, band_zero, zero_add, show val pos = 1 from rfl]
  ring

/-- The equality cases are part of the strict detector convention. -/
theorem band_cases (u : ℝ) : band u =
    if u ≤ 3/2 then 0 else if u ≤ 5/2 then 1 else if u ≤ 7/2 then -1 else 0 := by
  unfold band gate
  split_ifs <;> norm_num1 <;> linarith

def six (L R : List Sheet) : List ℤ :=
  let read := fun x y => tally (movie L R x y)
  [read 2 (-2), read (-2) 2, read 2 2, read 2 3, read 3 2, read 1 1]

/-- Exactly one pair of prepared lists supplies every view. -/
theorem six_values (A B : List Mark) :
    six (prepare A) (prepare B) =
      [balance A, balance B, balance A + balance B, balance A - balance B,
        balance B - balance A, balance A * balance B] := by
  have h (x y : ℝ) :
      tally (movie (prepare A) (prepare B) x y) =
        response x y (balance A) (balance B) := all_views A B x y
  simp only [six, h, response]
  norm_num [band, gate]
  constructor <;> ring

theorem substitute {A A' B B' : List Mark}
    (ha : balance A = balance A') (hb : balance B = balance B') (x y : ℝ) :
    balance (output A B x y) = balance (output A' B' x y) := by
  rw [all_views, all_views, ha, hb]

theorem cancel (L M R : List Mark) (s : Sign) (p q : ℝ) :
    balance (L ++ [⟨s,p⟩] ++ M ++ [⟨flip s,q⟩] ++ R) = balance (L ++ M ++ R) := by
  simp only [balance_append, balance_cons, balance_nil, val_flip]
  ring

theorem cancel_either (L M R B : List Mark) (s : Sign) (p q x y : ℝ) :
    let old := L ++ M ++ R
    let new := L ++ [⟨s,p⟩] ++ M ++ [⟨flip s,q⟩] ++ R
    balance (output new B x y) = balance (output old B x y) ∧
    balance (output B new x y) = balance (output B old x y) :=
  ⟨substitute (cancel L M R s p q) rfl x y, substitute rfl (cancel L M R s p q) x y⟩

theorem output_sites (A B : List Mark) (x y : ℝ) (m : Mark) (h : m ∈ output A B x y) :
    ∃ n : ℤ, 0 ≤ n ∧ n < 16 ∧ m.center = (n : ℝ) := by
  obtain ⟨v, hv, rfl⟩ := List.mem_map.mp h
  obtain ⟨a, _, b, _, e, f, _, _, he⟩ := (movie_iff _ _ _ _ _).mp hv
  rw [he]
  exact ⟨_, Int.emod_nonneg _ (by decide : (16:ℤ) ≠ 0),
    Int.emod_lt_of_pos _ (by decide : (16:ℤ) > 0), rfl⟩

inductive Expr where
  | port (n : ℕ)
  | node (x y : ℝ) (l r : Expr)

/-- A new preparation at each node consumes all records, including duplicates. -/
def run (inputs : ℕ → List Mark) : Expr → List Mark
  | .port n => inputs n
  | .node x y l r => output (run inputs l) (run inputs r) x y

def eval (values : ℕ → ℤ) : Expr → ℤ
  | .port n => values n
  | .node x y l r => response x y (eval values l) (eval values r)

theorem run_correct (I : ℕ → List Mark) (e : Expr) :
    balance (run I e) = eval (fun n => balance (I n)) e := by
  induction e with
  | port n => rfl
  | node x y l r hl hr => rw [run, all_views, hl, hr, eval]

theorem tree_substitute (I J : ℕ → List Mark) (h : ∀ n, balance (I n) = balance (J n))
    (e : Expr) : balance (run I e) = balance (run J e) := by
  rw [run_correct, run_correct, funext h]

/- Record volume is a different observable. Count each hit once with no sign. -/
def mass (u : ℝ) : ℤ := gate (2*u-2) + 2*gate (2*u) + gate (2*u+2)

def size (V : List Event) : ℤ := V.length

@[simp] theorem size_nil : size [] = 0 := rfl
@[simp] theorem size_append (V W : List Event) :
    size (V ++ W) = size V + size W := by simp [size]

theorem hit_size (l r : Point) : size (hit l r) = gate (l.z + r.z) := by
  unfold size gate
  rw [hit_length]
  split <;> rfl

theorem four_size (x y : ℝ) (a b : Sheet) :
    size (four x y a b) = mass (a.i*x + b.i*y) := by
  simp only [four, contacts, layers, size_append, hit_size, sample, val, Int.cast_neg, Int.cast_one, mass]
  ring_nf

theorem row_data_size (x y : ℝ) (a : Sheet) (B : List Mark) :
    size ((B.map dataSheet).flatMap (four x y a)) =
      mass (a.i*x+y) * B.length := by
  induction B with
  | nil => simp
  | cons b B ih =>
    simp only [List.map_cons, List.flatMap_cons, size_append, ih, four_size,
      dataSheet, one_mul, List.length_cons, Nat.cast_add, Nat.cast_one]
    ring

theorem row_size (x y : ℝ) (a : Sheet) (B : List Mark) :
    size ((prepare B).flatMap (four x y a)) =
      mass (a.i*x) + mass (a.i*x+y) * B.length := by
  unfold prepare
  rw [List.flatMap_cons, size_append, four_size, row_data_size]
  simp [guide]

theorem data_size (x y : ℝ) (A B : List Mark) :
    size (movie (A.map dataSheet) (prepare B) x y) =
      mass x * A.length + mass (x+y) * A.length * B.length := by
  unfold movie
  induction A with
  | nil => simp
  | cons a A ih =>
    rw [List.map_cons, List.flatMap_cons, size_append, ih, row_size, List.length_cons]
    simp only [dataSheet, one_mul, Nat.cast_add, Nat.cast_one]
    ring

theorem volume (A B : List Mark) (x y : ℝ) :
    ((output A B x y).length : ℤ) =
      mass x * A.length + mass y * B.length + mass (x+y) * A.length * B.length := by
  rw [output, List.length_map]
  change size (movie (guide :: A.map dataSheet) (prepare B) x y) = _
  have step : ∀ a L, movie (a :: L) (prepare B) x y =
      (prepare B).flatMap (four x y a) ++ movie L (prepare B) x y :=
    fun _ _ => List.flatMap_cons
  rw [step, size_append, row_size, data_size]
  simp only [guide, zero_mul, show mass 0 = 0 by norm_num [mass, gate], zero_add]
  ring

theorem sum_product_volume (A B : List Mark) :
    ((output A B 2 2).length : ℤ) = A.length + (B.length : ℤ) + 4 * (A.length : ℤ) * B.length ∧
    ((output A B 1 1).length : ℤ) = (A.length : ℤ) * B.length := by
  rw [volume, volume]
  norm_num [mass, gate]

/- Four pre-positioned material labels suffice. Selection sees only these fields. -/
inductive Label where
  | left2 | one | two | three
  deriving DecidableEq
open Label

def coord : Label → ℝ | left2 => -2 | one => 1 | two => 2 | three => 3

structure Rack where
  m2 : Layers
  p1 : Layers
  p2 : Layers
  p3 : Layers

def place (a : Sheet) : Rack :=
  ⟨layers a (-2), layers a 1, layers a 2, layers a 3⟩

def select (a : Rack) : Label → Layers
  | left2 => a.m2 | one => a.p1 | two => a.p2 | three => a.p3

def install (A : List Mark) : List Rack := (prepare A).map place

def observe (L R : List Rack) (i j : Label) : List Event :=
  L.flatMap fun a => R.flatMap fun b => contacts (select a i) (select b j)

theorem selection (a : Sheet) (i : Label) :
    select (place a) i = layers a (coord i) := by cases i <;> rfl

/-- Exact equality of event lists, not just equality of signed totals. -/
theorem fixed_record (A B : List Mark) (i j : Label) :
    observe (install A) (install B) i j =
    movie (prepare A) (prepare B) (coord i) (coord j) := by
  simp only [observe, install, List.flatMap_map, selection, movie, four]

def panel (L R : List Rack) : List ℤ :=
  let read := fun i j => tally (observe L R i j)
  [read two left2, read left2 two, read two two, read two three, read three two,
    read one one]

theorem fixed_six (A B : List Mark) :
    panel (install A) (install B) =
      [balance A, balance B, balance A + balance B, balance A - balance B,
        balance B - balance A, balance A * balance B] := by
  simp only [panel, fixed_record]
  exact six_values A B

theorem point_changes :
    (sample guide neg 1).start = 1/8 ∧ (sample guide neg 2).start = 1/4 ∧
    ¬ ∃ k : ℤ, (sample guide neg 1).start = (sample guide neg 2).start + 16 * (k : ℝ) := by
  norm_num [sample, guide, val]
  intro k hk
  have hl : (-1:ℝ) < (k:ℝ) := by linarith
  have hu : (k:ℝ) < 0 := by linarith
  have hl' : (-1:ℤ) < k := by exact_mod_cast hl
  have hu' : k < 0 := by exact_mod_cast hu
  omega

/- Stronger witness: one finite list with a label pair on each event.
   This records all 16 channels, without using a list of target answers. -/
def pack {α : Type} (i : Label) (xs : List α) := xs.map (fun x => (i,x))

def bank {α : Type} (f : Label → List α) :=
  pack left2 (f left2) ++ pack one (f one) ++ pack two (f two) ++ pack three (f three)

def extract {α : Type} (i : Label) (xs : List (Label × α)) :=
  xs.filterMap (fun p => if p.1 = i then some p.2 else none)

theorem extract_pack {α : Type} (i j : Label) (xs : List α) :
    extract i (pack j xs) = if j = i then xs else [] := by
  by_cases h : j = i
  · induction xs with
    | nil => simp [pack, extract]
    | cons a xs ih =>
      rw [if_pos h] at ih
      unfold pack extract at *
      simp only [List.map_cons, List.filterMap_cons, if_pos h, ih]
  · induction xs with
    | nil => simp [pack, extract]
    | cons a xs ih =>
      rw [if_neg h] at ih
      unfold pack extract at *
      simp only [List.map_cons, List.filterMap_cons, if_neg h, ih]

theorem extract_bank {α : Type} (f : Label → List α) (i : Label) :
    extract i (bank f) = f i := by
  have add (s t : List (Label × α)) :
      extract i (s ++ t) = extract i s ++ extract i t := by
    simp [extract]
  simp only [bank, add, extract_pack]
  cases i <;> simp

def archive (L R : List Rack) : List (Label × Label × Event) :=
  bank (fun i => bank (observe L R i))

theorem playback (A B : List Mark) (i j : Label) :
    extract j (extract i (archive (install A) (install B))) =
      movie (prepare A) (prepare B) (coord i) (coord j) := by
  rw [archive, extract_bank, extract_bank, fixed_record]

/- Coordinate errors change real contact times. The signed channel is locally constant. -/
theorem near_cut (n k : ℤ) (w : ℝ) (hw : |w| < 1/2) :
    (n : ℝ) + w ≤ (k : ℝ) + 1/2 ↔ n ≤ k := by
  have hv := abs_lt.mp hw
  constructor
  · intro h
    by_contra hnk
    have hkn : (k:ℝ) + 1 ≤ (n:ℝ) := by
      exact_mod_cast (show k + 1 ≤ n by omega)
    linarith
  · intro h
    have h' : (n:ℝ) ≤ (k:ℝ) := by exact_mod_cast h
    linarith

theorem near_band (n : ℤ) (w : ℝ) (hw : |w| < 1/2) :
    band (n + w) = band n := by
  have h (k : ℤ) :
      (n : ℝ) + w ≤ (k : ℝ) + 1/2 ↔ (n:ℝ) ≤ (k:ℝ) + 1/2 := by
    rw [near_cut n k w hw]
    simpa using (near_cut n k 0 (by norm_num)).symm
  have h1 := h 1
  have h2 := h 2
  have h3 := h 3
  norm_num at h1 h2 h3
  rw [band_cases, band_cases]
  norm_num
  simp only [h1, h2, h3]

theorem robust (A B : List Mark) (x y : ℤ) (u v : ℝ)
    (hu : |u| < 1/4) (hv : |v| < 1/4) :
    balance (output A B (x+u) (y+v)) = balance (output A B x y) := by
  have h₁ : |u| < 1/2 := by linarith
  have h₂ : |v| < 1/2 := by linarith
  have h₃ : |u+v| < 1/2 := by linarith [abs_add_le u v]
  rw [all_views, all_views, response, response, near_band x u h₁, near_band y v h₂]
  have hxy : (x:ℝ) + u + ((y:ℝ) + v) = ((x+y:ℤ):ℝ) + (u+v) := by push_cast; ring
  rw [hxy, near_band (x+y) _ h₃, Int.cast_add]

def plusOne : List Mark := [⟨pos,0⟩]
def minusOne : List Mark := [⟨neg,0⟩]

theorem sharp :
    balance (output plusOne plusOne 1 1) = 1 ∧
    balance (output plusOne plusOne (1-1/4) (1-1/4)) = 0 := by
  rw [all_views, all_views]
  norm_num [response, plusOne, val, band, gate]

/-- Integral centers and integral labels put every initial point on the eighth grid. -/
def onGrid (p : Point) : Prop := ∃ n : ℤ, 8 * p.start = (n:ℝ)

theorem sample_grid (a : Sheet) (e : Sign) (x : ℤ)
    (hc : ∃ k : ℤ, a.mark.center = (k:ℝ)) : onGrid (sample a e x) := by
  obtain ⟨k,hk⟩ := hc
  refine ⟨8*k + val (sample a e x).dir * x, ?_⟩
  simp only [sample, hk]
  push_cast
  ring

theorem grid_lap (l r : Point) (hl : onGrid l) (hr : onGrid r) :
    ∃! k : ℤ, 0 ≤ k ∧ k < 128 ∧ meet l r ((k:ℝ) / 8) := by
  obtain ⟨a, ha⟩ := hl
  obtain ⟨b, hb⟩ := hr
  let k := val l.dir * (b-a) - 128 * ⌊phase l r / 16⌋
  have hk : (k:ℝ) = 8 * arrival l r := by
    unfold k arrival
    push_cast
    rw [← ha, ← hb]
    unfold phase
    ring
  have hm : meet l r ((k:ℝ) / 8) := (meet_iff _ _ _).mpr (by linarith)
  have lo : (0:ℝ) ≤ (k:ℝ) := by linarith [hm.1]
  have hi : (k:ℝ) < 128 := by linarith [hm.2.1]
  refine ⟨k, ⟨by exact_mod_cast lo, by exact_mod_cast hi, hm⟩, ?_⟩
  rintro j ⟨_, _, hj⟩
  have he := (meet_iff _ _ _).mp hj
  exact_mod_cast (show (j:ℝ) = (k:ℝ) by linarith)

theorem integer_probe_lap (a b : Sheet) (e f : Sign) (x y : ℤ)
    (ha : ∃ k : ℤ, a.mark.center = (k:ℝ)) (hb : ∃ k : ℤ, b.mark.center = (k:ℝ)) :
    ∃! k : ℤ, 0 ≤ k ∧ k < 128 ∧
      meet (sample a e x) (sample b f y) ((k:ℝ) / 8) :=
  grid_lap _ _ (sample_grid a e x ha) (sample_grid b f y hb)

/- Falsification controls on the actual encounter model. -/
theorem zero_not_empty :
    let C : List Mark := [⟨pos,0⟩, ⟨neg,0⟩]
    balance (output C plusOne 1 1) = balance (output [] plusOne 1 1) ∧
    ((output C plusOne 1 1).length : ℤ) = 2 ∧
    ((output [] plusOne 1 1).length : ℤ) = 0 := by
  dsimp only
  rw [all_views, all_views, volume, volume]
  norm_num [plusOne, val, mass, gate]

theorem face_matters :
    let p := sample (dataSheet ⟨pos,0⟩) pos 1
    p.z + p.z > 5 ∧ val (face p.dir p.dir) = 1 ∧ val p.dir = -1 := by
  norm_num [sample, dataSheet, val, flip, face]

theorem double_endpoint :
    let p := sample (dataSheet ⟨pos,0⟩) pos 1
    meet p p 0 ∧ ¬ meet p p 16 ∧
    p.start + (val p.dir : ℝ) * 16 = p.start + 16 * (-1 : ℝ) := by
  dsimp only
  refine ⟨⟨by norm_num, by norm_num, 0, by simp⟩, ?_, ?_⟩
  · exact fun h => (lt_irrefl _ h.2.1)
  · norm_num [sample, dataSheet, flip, val]

theorem missed_tick :
    let p := sample (dataSheet ⟨pos,0⟩) pos 1
    let q := sample (dataSheet ⟨neg,0⟩) pos 1
    p.z + q.z > 5 ∧ meet p q (63/4) ∧ ¬ ∃ k : ℤ, meet p q k := by
  dsimp only
  let p := sample (dataSheet ⟨pos,0⟩) pos 1
  let q := sample (dataSheet ⟨neg,0⟩) pos 1
  have h : meet p q (63/4) :=
    ⟨by norm_num, by norm_num, -1, by norm_num [p, q, sample, dataSheet, flip, val]⟩
  refine ⟨by norm_num [sample, dataSheet, val], h, ?_⟩
  rintro ⟨k,hk⟩
  have he : (k:ℝ) = 63/4 := ((meet_iff p q k).mp hk).trans ((meet_iff p q _).mp h).symm
  have hk' : 4 * k = 63 := by exact_mod_cast (show 4 * (k:ℝ) = 63 by linarith)
  omega

theorem simultaneous :
    let D : List Mark := [⟨pos,0⟩, ⟨pos,0⟩]
    (movie (prepare D) (prepare plusOne) 1 1).map Event.time = [0,0] ∧
    balance (output D plusOne 1 1) = 2 := by
  dsimp only
  constructor
  · norm_num [movie, prepare, plusOne, four, contacts, layers, hit, sample, guide,
      dataSheet, val, flip, recordAt, arrival, phase]
  · rw [all_views]
    norm_num [response, plusOne, val, band, gate]

/- Every named theorem is checked for transitive axiom dependencies. -/
#print axioms meet_iff
#print axioms one_lap
#print axioms hit_iff
#print axioms hit_length
#print axioms movie_iff
#print axioms face_value
#print axioms hit_value
#print axioms val_flip
#print axioms four_value
#print axioms band_zero
#print axioms row_data
#print axioms row
#print axioms data_value
#print axioms all_views
#print axioms band_cases
#print axioms six_values
#print axioms substitute
#print axioms cancel
#print axioms cancel_either
#print axioms output_sites
#print axioms run_correct
#print axioms tree_substitute
#print axioms hit_size
#print axioms four_size
#print axioms row_data_size
#print axioms row_size
#print axioms data_size
#print axioms volume
#print axioms sum_product_volume
#print axioms selection
#print axioms fixed_record
#print axioms fixed_six
#print axioms point_changes
#print axioms extract_pack
#print axioms extract_bank
#print axioms playback
#print axioms near_cut
#print axioms near_band
#print axioms robust
#print axioms sharp
#print axioms sample_grid
#print axioms grid_lap
#print axioms integer_probe_lap
#print axioms zero_not_empty
#print axioms face_matters
#print axioms double_endpoint
#print axioms missed_tick
#print axioms simultaneous

end SixViews
