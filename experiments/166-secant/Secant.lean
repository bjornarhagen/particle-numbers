import Std
open Lean.Grind
namespace Secant

/- In 156 the force after the velocity shift is F(x) = (A - |x|²) x.
   The following argument works over a linearly ordered commutative ring
   with the indicated Lean.Grind structures. It uses only endpoint radii.
   The final growth theorem assumes the local scalar energy inequalities.
   No PDE construction, chart integration or numerical data enter here. -/

variable {R : Type} [CommRing R] [LE R] [LT R] [Std.IsLinearOrder R]
    [Std.LawfulOrderLT R] [OrderedRing R]

def norm2 (a b : R) : R := a*a+b*b

theorem nonnegative (x : R) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact OrderedRing.mul_nonneg h h
  · have h' : 0 ≤ -x := by grind
    have hh := OrderedRing.mul_nonneg h' h'
    grind

theorem norm2_nonneg (x y : R) : 0 ≤ norm2 x y := by
  have h := nonnegative x
  have k := nonnegative y
  unfold norm2
  grind

theorem square_le (x m : R) (lo : -m ≤ x) (hi : x ≤ m) : x*x ≤ m*m := by
  have hl : 0 ≤ m+x := by grind
  have hr : 0 ≤ m-x := by grind
  have prod := OrderedRing.mul_nonneg hl hr
  grind

theorem cauchy (a b p q : R) :
    (a*p+b*q)*(a*p+b*q) ≤ norm2 a b * norm2 p q := by
  have h := nonnegative (a*q-b*p)
  unfold norm2
  grind

theorem projection (c n k h m : R)
    (n0 : 0 ≤ n) (k0 : 0 ≤ k) (h0 : 0 ≤ h) (hk : h ≤ n*k)
    (lower : -m ≤ c-k) (upper : c ≤ m) :
    c*c*n + (k-2*c)*h ≤ m*m*n := by
  by_cases sign : 0 ≤ k-2*c
  · have h1 : c-k ≤ m := by grind
    have h2 := OrderedRing.mul_le_mul_of_nonneg_right (square_le _ _ lower h1) n0
    have h3 := OrderedRing.mul_le_mul_of_nonneg_left hk sign
    grind
  · have h1 : -m ≤ c := by grind
    have h2 := OrderedRing.mul_le_mul_of_nonneg_right (square_le _ _ h1 upper) n0
    have h3 : 0 ≤ 2*c-k := by grind
    have h4 := OrderedRing.mul_nonneg h3 h0
    grind

theorem applied (a b p q c m : R)
    (lower : -m ≤ c-norm2 p q) (upper : c ≤ m) :
    norm2 (c*a-(a*p+b*q)*p) (c*b-(a*p+b*q)*q) ≤ m*m*norm2 a b := by
  have aux := projection c _ _ _ m (norm2_nonneg a b) (norm2_nonneg p q)
    (nonnegative (a*p+b*q)) (cauchy a b p q) lower upper
  have eq : norm2 (c*a-(a*p+b*q)*p) (c*b-(a*p+b*q)*q) =
      c*c*norm2 a b + (norm2 p q-2*c)*((a*p+b*q)*(a*p+b*q)) := by
    unfold norm2
    grind
  rw [eq]
  exact aux

def coeff (A x y u v : R) := 2*A - norm2 x y - norm2 u v

omit [LE R] [LT R] [Std.IsLinearOrder R] [Std.LawfulOrderLT R] [OrderedRing R] in
theorem secant_first (A x y u v : R) :
    2*((A-norm2 x y)*x-(A-norm2 u v)*u) =
      coeff A x y u v * (x-u) - ((x-u)*(x+u)+(y-v)*(y+v))*(x+u) := by
  unfold coeff norm2
  grind

omit [LE R] [LT R] [Std.IsLinearOrder R] [Std.LawfulOrderLT R] [OrderedRing R] in
theorem secant_second (A x y u v : R) :
    2*((A-norm2 x y)*y-(A-norm2 u v)*v) =
      coeff A x y u v * (y-v) - ((x-u)*(x+u)+(y-v)*(y+v))*(y+v) := by
  unfold coeff norm2
  grind

theorem scale (a b c B : R)
    (h : norm2 (2*a) (2*b) ≤ (2*B)*(2*B)*c) :
    norm2 a b ≤ B*B*c := by
  unfold norm2 at *
  grind

theorem secant (A x y u v L H B : R)
    (lo1 : L ≤ norm2 x y) (lo2 : L ≤ norm2 u v)
    (hi1 : norm2 x y ≤ H) (hi2 : norm2 u v ≤ H)
    (left : A-L ≤ B) (right : 3*H-A ≤ B) :
    norm2 ((A-norm2 x y)*x-(A-norm2 u v)*u)
      ((A-norm2 x y)*y-(A-norm2 u v)*v) ≤ B*B*norm2 (x-u) (y-v) := by
  have up : coeff A x y u v ≤ 2*B := by
    unfold coeff
    grind
  have sum : norm2 (x+u) (y+v) ≤ 2*(norm2 x y + norm2 u v) := by
    have h := norm2_nonneg (x-u) (y-v)
    unfold norm2 at *
    grind
  have low : -(2*B) ≤ coeff A x y u v - norm2 (x+u) (y+v) := by
    unfold coeff
    grind
  apply scale
  rw [secant_first, secant_second]
  exact applied _ _ _ _ _ _ low up

theorem growth (D P Q Y B delta : R) (hb : 0 ≤ B)
    (budget : 4*P*P+9*Q*Q ≤ 4*Y*Y)
    (energy : 4*D ≤ -(Y*Y)+4*B*P*Q+4*delta*Y) :
    12*D ≤ (4*B-3)*(Y*Y)+12*delta*Y := by
  have slack := nonnegative (2*P-3*Q)
  have bound : 3*P*Q ≤ Y*Y := by grind
  have weighted := OrderedRing.mul_le_mul_of_nonneg_left bound hb
  grind

end Secant
