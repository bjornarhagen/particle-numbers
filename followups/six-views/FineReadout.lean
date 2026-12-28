import Encounters

noncomputable section
namespace SixViews
open Label Sign

/- Additional detector. Read the time and site to eighths, and the emitted sign.
   No query labels, branch identity or directions are in its record. -/
def id8 : Label → ℤ | left2 => -2 | one => 1 | two => 2 | three => 3
theorem id_cast (i : Label) : coord i = ((id8 i):ℝ) := by cases i <;> norm_num [id8, coord]

def residue (x : ℝ) : ℤ := ⌊8*x⌋ % 8
def dist8 (k : ℤ) : ℤ := min (k % 8) ((-k) % 8)

structure Stamp where
  t8 : ℤ
  p8 : ℤ
  s : Sign

def measured (r : Point) (v : Event) : Stamp :=
  ⟨residue v.time, residue r.start, v.out.sign⟩

def observed (v : Stamp) : ℤ × ℤ := (v.t8, dist8 v.p8)
def signature (i j : Label) (s : Sign) : ℤ × ℤ :=
  ((val s * id8 j - id8 i) % 8, dist8 (id8 j))

theorem reduce8 (x : ℝ) (k n : ℤ) (h : 8*x = (k:ℝ) + 8*(n:ℝ)) :
    residue x = k % 8 := by
  have hh : 8*x = ((k+8*n : ℤ):ℝ) := by push_cast; exact h
  rw [residue, hh, Int.floor_intCast]
  omega

def integral (a : Sheet) := ∃ k : ℤ, a.mark.center = (k:ℝ)

theorem sample_start (a : Sheet) (e : Sign) (i : Label) {k : ℤ}
    (hk : a.mark.center = (k:ℝ)) :
    let p := sample a e (coord i)
    p.start = (k:ℝ) + (val p.dir:ℝ) * (id8 i:ℝ)/8 := by
  simp only [sample, hk, id_cast]

theorem site_residue (b : Sheet) (f : Sign) (j : Label) (hb : integral b) :
    let r := sample b f (coord j)
    dist8 (residue r.start) = dist8 (id8 j) := by
  obtain ⟨n,hn⟩ := hb
  let r := sample b f (coord j)
  have hp : residue r.start = (val r.dir * id8 j) % 8 := by
    apply reduce8 _ _ n
    have hs : r.start = (n:ℝ) + (val r.dir:ℝ)*(id8 j:ℝ)/8 := sample_start b f j hn
    rw [hs]
    push_cast
    ring
  change dist8 (residue r.start) = _
  rw [hp]
  cases r.dir <;> cases j <;> decide

theorem time_residue (a b : Sheet) (e f : Sign) (i j : Label)
    (ha : integral a) (hb : integral b) :
    let l := sample a e (coord i)
    let r := sample b f (coord j)
    residue (arrival l r) = (val (face l.dir r.dir) * id8 j - id8 i) % 8 := by
  obtain ⟨m,hm⟩ := ha
  obtain ⟨n,hn⟩ := hb
  let l := sample a e (coord i)
  let r := sample b f (coord j)
  have hl : l.start = (m:ℝ) + (val l.dir:ℝ)*(id8 i:ℝ)/8 := sample_start a e i hm
  have hr : r.start = (n:ℝ) + (val r.dir:ℝ)*(id8 j:ℝ)/8 := sample_start b f j hn
  change residue (arrival l r) = (val (face l.dir r.dir) * id8 j - id8 i) % 8
  apply reduce8 _ _ (val l.dir * (n-m) - 16 * ⌊phase l r / 16⌋)
  rw [arrival, face_value]
  unfold phase
  rw [hl,hr]
  cases l.dir <;> norm_num [show val neg = -1 from rfl, show val pos = 1 from rfl] <;> ring

inductive Target where
  | add | sub | rev | mul

def wants : Target → Label × Label
 | .add => (two,two)
 | .sub => (two,three)
 | .rev => (three,two)
 | .mul => (one,one)

def selects (w : Target) (i j : Label) : Bool :=
  (i,j) == wants w || ((i,j) == (left2,left2) && wants w == (two,two))

def accepts (w : Target) (v : Stamp) : Bool :=
  observed v == signature (wants w).1 (wants w).2 v.s

theorem code_table (i j : Label) (s : Sign) (w : Target) :
    (signature i j s == signature (wants w).1 (wants w).2 s) = selects w i j := by
  cases i <;> cases j <;> cases s <;> cases w <;> decide

def scan (w : Target) (vs : List Stamp) : ℤ :=
  (vs.map fun v => if accepts w v then val v.s else 0).sum

@[simp] theorem scan_nil (w : Target) : scan w [] = 0 := rfl
@[simp] theorem scan_append (w : Target) (xs ys : List Stamp) :
    scan w (xs ++ ys) = scan w xs + scan w ys := by simp [scan]

def detect (l r : Point) := (hit l r).map (measured r)

theorem scan_hit (w : Target) (a b : Sheet) (e f : Sign) (i j : Label)
    (ha : integral a) (hb : integral b) :
    let l := sample a e (coord i)
    let r := sample b f (coord j)
    scan w (detect l r) = if selects w i j then tally (hit l r) else 0 := by
  let l := sample a e (coord i)
  let r := sample b f (coord j)
  have h : observed (measured r (recordAt l r (arrival l r))) =
      signature i j (face l.dir r.dir) :=
    Prod.ext (time_residue a b e f i j ha hb) (site_residue b f j hb)
  have hx : accepts w (measured r (recordAt l r (arrival l r))) = selects w i j := by
    rw [accepts, h]
    exact code_table i j (face l.dir r.dir) w
  change scan w (detect l r) = if selects w i j then tally (hit l r) else 0
  unfold detect hit
  split
  · simp only [scan, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil,
      hx, add_zero, tally, balance_cons, balance_nil]
    rfl
  · simp

def block (p q : Layers) : List Stamp :=
  detect p.1 q.1 ++ detect p.1 q.2 ++ detect p.2 q.1 ++ detect p.2 q.2

theorem scan_block (w : Target) (a b : Sheet) (i j : Label)
    (ha : integral a) (hb : integral b) :
    scan w (block (layers a (coord i)) (layers b (coord j))) =
      if selects w i j then tally (four (coord i) (coord j) a b) else 0 := by
  simp only [block, four, contacts, layers, scan_append, tally_append,
    scan_hit w a b _ _ i j ha hb]
  split <;> simp

def cell (L R : List Rack) (i j : Label) :=
  L.flatMap fun a => R.flatMap fun b => block (select a i) (select b j)

def grid (A : List Mark) := ∀ m ∈ A, ∃ n : ℤ, m.center = (n:ℝ)

theorem prepared_integral (A : List Mark) (h : grid A) (a : Sheet) (ha : a ∈ prepare A) :
    integral a := by
  rw [prepare, List.mem_cons] at ha
  rcases ha with rfl|ha
  · exact ⟨0, by simp [guide]⟩
  · obtain ⟨m, hm, rfl⟩ := List.mem_map.mp ha
    exact h m hm

theorem scan_list {α : Type} (w : Target) (xs : List α)
    (f : α → List Stamp) (g : α → List Event) (c : Bool)
    (h : ∀ a ∈ xs, scan w (f a) = if c then tally (g a) else 0) :
    scan w (xs.flatMap f) = if c then tally (xs.flatMap g) else 0 := by
  induction xs with
  | nil => simp
  | cons a xs ih =>
    rw [List.flatMap_cons, List.flatMap_cons, scan_append, tally_append,
        h a (by simp), ih (fun b hb => h b (by simp [hb]))]
    split <;> simp

theorem scan_cell (w : Target) (A B : List Mark) (i j : Label) (ha : grid A) (hb : grid B) :
    scan w (cell (install A) (install B) i j) =
      if selects w i j then response (coord i) (coord j) (balance A) (balance B) else 0 := by
  have ht : tally (movie (prepare A) (prepare B) (coord i) (coord j)) =
      response (coord i) (coord j) (balance A) (balance B) := all_views _ _ _ _
  rw [← ht]
  simp only [cell, install, List.flatMap_map, selection, movie]
  apply scan_list
  intro a ha'
  apply scan_list
  intro b hb'
  exact scan_block w a b i j (prepared_integral A ha a ha') (prepared_integral B hb b hb')

def each (f : Label → List Stamp) :=
  f left2 ++ f one ++ f two ++ f three

/-- No explicit channel identifiers survive concatenation. Scan is additive. -/
def capture (L R : List Rack) := each (fun i => each (cell L R i))

theorem scan_values (w : Target) (A B : List Mark) (ha : grid A) (hb : grid B) :
    scan w (capture (install A) (install B)) =
    match w with
    | .add => balance A + balance B
    | .sub => balance A - balance B
    | .rev => balance B - balance A
    | .mul => balance A * balance B := by
  simp only [capture, each, scan_append, scan_cell w A B _ _ ha hb]
  cases w <;> simp +decide <;> norm_num [coord, response, band, gate] <;> ring

def recover (vs : List Stamp) : List ℤ :=
  let s := scan .add vs
  let d := scan .sub vs
  [(s+d)/2, (s-d)/2, s, d, scan .rev vs, scan .mul vs]

theorem unlabelled_six (A B : List Mark) (ha : grid A) (hb : grid B) :
    recover (capture (install A) (install B)) = panel (install A) (install B) := by
  simp only [recover, scan_values _ A B ha hb, fixed_six, List.cons.injEq]
  exact ⟨by omega, by omega, trivial⟩

theorem scan_perm (w : Target) {U V : List Stamp} (h : List.Perm U V) :
    scan w U = scan w V := by
  unfold scan
  exact (h.map _).sum_eq

theorem arbitrary_order (A B : List Mark) (ha : grid A) (hb : grid B)
    (V : List Stamp) (h : V.Perm (capture (install A) (install B))) :
    recover V = [balance A, balance B, balance A + balance B, balance A - balance B,
      balance B - balance A, balance A * balance B] := by
  rw [← fixed_six, ← unlabelled_six A B ha hb]
  simp only [recover, scan_perm _ h]

/-- A direct left-only vs right-only query cannot use the same local classification. -/
theorem phase_alias (s : Sign) :
    signature two left2 s = signature left2 two s := by
  cases s <;> decide

#print axioms id_cast
#print axioms reduce8
#print axioms sample_start
#print axioms site_residue
#print axioms time_residue
#print axioms code_table
#print axioms scan_hit
#print axioms scan_block
#print axioms prepared_integral
#print axioms scan_list
#print axioms scan_cell
#print axioms scan_values
#print axioms unlabelled_six
#print axioms scan_perm
#print axioms arbitrary_order
#print axioms phase_alias

end SixViews
