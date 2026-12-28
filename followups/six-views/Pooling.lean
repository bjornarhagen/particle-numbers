import Encounters

noncomputable section
namespace SixViews
open Label

/- What if one detector merely adds all records, forgetting the channel labels? -/
def pooled (A B : List Mark) : List Event :=
  (archive (install A) (install B)).map (fun p => p.2.2)

theorem pooled_list (A B : List Mark) :
    pooled A B =
    let row := fun x =>
      movie (prepare A) (prepare B) x (-2) ++ movie (prepare A) (prepare B) x 1 ++
      movie (prepare A) (prepare B) x 2 ++ movie (prepare A) (prepare B) x 3
    row (-2) ++ row 1 ++ row 2 ++ row 3 := by
  simp only [pooled, archive, bank, pack, List.map_append, List.map_map,
    Function.comp_def, fixed_record, coord]
  simp

theorem pooled_value (A B : List Mark) :
    tally (pooled A B) = -(balance A * balance B) := by
  have h (x y : ℝ) :
      tally (movie (prepare A) (prepare B) x y) =
        response x y (balance A) (balance B) := all_views A B x y
  rw [pooled_list]
  simp only [tally_append, h, response]
  norm_num [band, gate]
  ring

theorem pooled_size (A B : List Mark) :
    size (pooled A B) =
      16 * (A.length:ℤ) + 16 * B.length + 31 * A.length * B.length := by
  have h (x y : ℝ) :
      size (movie (prepare A) (prepare B) x y) =
      mass x * A.length + mass y * B.length + mass (x+y) * A.length * B.length := by
    simpa only [output, List.length_map, size] using volume A B x y
  rw [pooled_list]
  simp only [size_append, h]
  norm_num [mass, gate]
  ring

/-- Even a decoder seeing both total and volume cannot always return the right input. -/
theorem pooled_not_sufficient :
    ¬ ∃ decoder : ℤ → ℤ → ℤ, ∀ A B : List Mark,
      decoder (size (pooled A B)) (tally (pooled A B)) = balance B := by
  rintro ⟨decode, h⟩
  have hp := h [] plusOne
  have hm := h [] minusOne
  norm_num [pooled_size, pooled_value, plusOne, minusOne, val] at hp hm
  omega

#print axioms pooled_list
#print axioms pooled_value
#print axioms pooled_size
#print axioms pooled_not_sufficient
end SixViews
