import Std
open Lean.Grind
namespace Protection

variable {R : Type} [CommRing R] [LE R] [LT R] [Std.IsLinearOrder R]
    [Std.LawfulOrderLT R] [OrderedRing R]

/- Conditional energy estimate for experiment 115, over any linearly ordered
   commutative ring with the indicated Lean.Grind structures.

   H i denotes the half-step energy between layers i−1 and i.
   z i is the norm of the centered velocity at i. v i is the norm of
   (u_i−u_{i−1})/d. A i and B i are the signed ledger corrections formed
   using (1−|u_i|²) and d²/4 times the squared velocity, summed with spatial
   weight h. A uses the previous interval and B uses the next interval.

   The intended scalars are g=dγ, ell=λ, τ=d²SD/2, c=4τ/λ².
   Thus c*(2−g) and c*(2+g) are the coefficients of the two successive
   squared centered velocities in the correction bound. The smaller
   dissipation coefficient is g−4c. The proof allows equality in that
   margin. Strict positivity is needed to bound the unweighted sum by
   division, using a separate lower bound for H.

   ASSUMPTIONS. The step identity, local norm estimates, initial and
   endpoint inequalities, and numerical margins are fields of Ledger.
   They are not derived here from the spatial stencil or tabulated data.
   In particular stop requires a bound only on H i, and correction and
   velocity require a bound only on H (i+1). No global energy bound is
   assumed. The conclusion is conditional on those local facts at every
   index and exact arithmetic. This proof does not formalize the spatial
   interpolation, winding argument, solver or rounding error.

   CONCLUSION. Ledger.all_future derives the upper bound for every H (i+1),
   the cumulative budget through update i and the monotonicity of the
   corrected ledger. Ledger.invariant includes the initial energy bound.
-/

theorem velocity_square (u v w ell g : R) (hu : 0 ≤ ell*u)
    (hg : 0 ≤ g) (hsmall : g ≤ 2)
    (h : ell*u ≤ (2-g)*v + (2+g)*w) :
    (ell*ell)*(u*u) ≤ 4*((2-g)*(v*v)+(2+g)*(w*w)) := by
  have h0 : 0 ≤ 2-g := by grind
  have h1 : 0 ≤ 2+g := by grind
  have h2 : 0 ≤ (v-w)*(v-w) := by
    by_cases hd : 0 ≤ v-w
    · exact OrderedRing.mul_nonneg hd hd
    · have hm : 0 ≤ w-v := by grind
      have hh := OrderedRing.mul_nonneg hm hm
      grind
  have mask := OrderedRing.mul_nonneg (OrderedRing.mul_nonneg h0 h1) h2
  have up := OrderedRing.mul_le_mul_of_nonneg_left h hu
  have hright := OrderedRing.mul_le_mul_of_nonneg_right h (Std.le_trans hu h)
  grind

structure Ledger (R : Type) [CommRing R] [LE R] [LT R] where
  H : Nat → R
  z : Nat → R
  v : Nat → R
  A : Nat → R
  B : Nat → R
  J : R
  η : R
  ξ : R
  g : R
  c : R
  ell : R
  τ : R
  damping : 4*c ≤ g
  coeff : 0 ≤ c
  calibrate : c*(ell*ell) = 4*τ
  smallStep : g ≤ 2
  ηpos : 0 < η
  initial : H 0 ≤ J
  budget : ξ*H 0 ≤ η*J
  admissible : ∀ i, 0 ≤ ell*v (i+1)
  start : H 0 + A 0 ≤ ξ*H 0
  step : ∀ i, H (i+1) + B i + g*(z i*z i) = H i + A i
  stop : ∀ i, H i ≤ J → η*H (i+1) ≤ H (i+1) + B i
  correction : ∀ i, H (i+1) ≤ J → A (i+1) - B i ≤ τ*(v (i+1)*v (i+1))
  velocity : ∀ i, H (i+1) ≤ J →
    ell*v (i+1) ≤ (2-g)*z i + (2+g)*z (i+1)

namespace Ledger

variable (e : Ledger R)

def Z (i : Nat) := e.z i * e.z i

theorem nonneg (i : Nat) : 0 ≤ e.Z i := by
  unfold Z
  by_cases hp : 0 ≤ e.z i
  · exact OrderedRing.mul_nonneg hp hp
  · have hn : 0 ≤ -e.z i := by grind
    have h := OrderedRing.mul_nonneg hn hn
    grind

def spent (z : Nat → R) : Nat → R
  | 0 => 0
  | n+1 => spent z n + z n

def adjusted (i : Nat) : R :=
  e.H (i+1) + e.B i + e.c*(2-e.g)*e.Z i

theorem drift (i : Nat) (h : e.H (i+1) ≤ e.J) :
    e.A (i+1) - e.B i ≤
      e.c*(2-e.g)*e.Z i + e.c*(2+e.g)*e.Z (i+1) := by
  have positive : 0 ≤ e.g := by
    have hg := e.damping
    have hc := e.coeff
    grind
  have sq := velocity_square _ _ _ _ _ (e.admissible i) positive e.smallStep (e.velocity i h)
  have h1 := OrderedRing.mul_le_mul_of_nonneg_left sq e.coeff
  have h2 : e.c*((e.ell*e.ell)*(e.v (i+1)*e.v (i+1))) =
      4*e.τ*(e.v (i+1)*e.v (i+1)) := by
    have hc := e.calibrate
    grind
  have h3 := e.correction i h
  unfold Z
  grind

theorem descent (i : Nat) (h : e.H (i+1) ≤ e.J) :
    e.adjusted (i+1) + (e.g-4*e.c)*e.Z (i+1) ≤ e.adjusted i := by
  have step := e.step (i+1)
  have drift := e.drift i h
  change e.H (i+1+1) + e.B (i+1) + e.g*e.Z (i+1) = _ at step
  unfold adjusted
  grind

theorem base : e.adjusted 0 + (e.g-4*e.c)*spent e.Z 1 ≤ e.ξ*e.H 0 := by
  have step := e.step 0
  change e.H 1 + e.B 0 + e.g*e.Z 0 = _ at step
  have start := e.start
  have hp : 0 ≤ 2+e.g := by
    have h := e.damping
    have k := e.coeff
    grind
  have h := OrderedRing.mul_nonneg (OrderedRing.mul_nonneg e.coeff hp) (e.nonneg 0)
  simp only [spent,adjusted]
  grind

theorem spent_nonneg (n : Nat) : 0 ≤ spent e.Z n := by
  induction n with
  | zero => exact Std.le_refl _
  | succ n ih =>
    have hz := e.nonneg n
    rw [spent]
    grind

theorem lower (i : Nat) (h : e.H i ≤ e.J) :
    e.η*e.H (i+1) ≤ e.adjusted i := by
  have hs : 0 ≤ 2-e.g := by
    have h0 := e.smallStep
    grind
  have h1 := OrderedRing.mul_nonneg (OrderedRing.mul_nonneg e.coeff hs) (e.nonneg i)
  have h2 := e.stop i h
  unfold adjusted
  grind

theorem close (i : Nat) (hi : e.H i ≤ e.J)
    (h : e.adjusted i + (e.g-4*e.c)*spent e.Z (i+1) ≤ e.ξ*e.H 0) :
    e.H (i+1) ≤ e.J := by
  have hm : 0 ≤ e.g - 4*e.c := by
    have h0 := e.damping
    grind
  have h1 := OrderedRing.mul_nonneg hm (e.spent_nonneg (i+1))
  have h2 := e.lower i hi
  have h3 := e.budget
  apply Classical.byContradiction
  intro hn
  have lt : e.J < e.H (i+1) := by grind
  have h4 := OrderedRing.mul_lt_mul_of_pos_left lt e.ηpos
  grind

theorem invariant (i : Nat) :
    e.H i ≤ e.J ∧
    e.adjusted i + (e.g-4*e.c)*spent e.Z (i+1) ≤ e.ξ*e.H 0 := by
  induction i with
  | zero => exact ⟨e.initial, e.base⟩
  | succ i ih =>
    have next := e.close i ih.1 ih.2
    have step := e.descent i next
    refine ⟨next, ?_⟩
    rw [spent]
    have prev := ih.2
    grind

theorem all_future (i : Nat) :
    e.H (i+1) ≤ e.J ∧
    e.η*e.H (i+1) + (e.g-4*e.c)*spent e.Z (i+1) ≤ e.ξ*e.H 0 ∧
    e.adjusted (i+1) ≤ e.adjusted i := by
  have now := e.invariant i
  have bound := e.close i now.1 now.2
  have step := e.descent i bound
  have left := e.lower i now.1
  have hm : 0 ≤ e.g - 4*e.c := by
    have h0 := e.damping
    grind
  have right := OrderedRing.mul_nonneg hm (e.nonneg (i+1))
  exact ⟨bound, by grind, by grind⟩

end Ledger
end Protection
