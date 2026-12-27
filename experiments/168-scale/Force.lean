import Std
open Lean.Grind
namespace Force

/- Algebra for comparing the physical energy of two waves.
   The first identity uses x,y and u,v as the two real components of
   each field at the same spatial point. The second treats the integrated
   wave identities as hypotheses, with all denominators cleared.
   Differentiation, integration by parts, estimates and the numerical
   construction of either trajectory are outside these two lemmas. -/

variable {R : Type} [CommRing R]

def radial (x y : R) : R := 1 - x*x - y*y

theorem cubic_error (x y u v : R) :
    radial x y * radial x y - radial u v * radial u v
      + 2*((x-u)*(radial x y*x + radial u v*u)
      + (y-v)*(radial x y*y + radial u v*v))
    = (radial x y - radial u v)*((x-u)*(x-u)+(y-v)*(y-v)) := by
  unfold radial
  grind

/- D is the total energy difference. K, X and V are differences in
   squared speed, squared gradient and potential energy respectively.
   Q is the field difference paired with the sum of the velocities.
   F pairs the field difference with the sum of the forces.
   C integrates the right side of cubic_error. -/
theorem corrected_balance (D Dt K X V Q Qt F C gamma : R)
    (energy : 2*D = K + X + 2*V)
    (loss : Dt = -(gamma*K))
    (wave : Qt + gamma*Q = K - X + F)
    (force : C = 4*V + 2*F) :
    4*Dt + 2*gamma*Qt + gamma*(4*D + 2*gamma*Q) = gamma*C := by
  rw [loss, force]
  have e : 4*D = 2*(K+X+2*V) := by
    calc
      4*D = 2*(2*D) := by grind
      _ = 2*(K+X+2*V) := by rw [energy]
  have q : Qt = K-X+F-gamma*Q := by
    calc
      Qt = (Qt+gamma*Q)-gamma*Q := by grind
      _ = K-X+F-gamma*Q := by rw [wave]
  rw [e, q]
  grind

end Force
