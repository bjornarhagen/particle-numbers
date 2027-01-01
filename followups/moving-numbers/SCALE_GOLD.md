# Why the reciprocal golden ratio appears in a scale correction

Experimental · [Two-channel arithmetic](SCALE_PAIR.md) · [Packet program](scale_gold.py) · [Change the rule](scale_alternatives.py) · [Optimal corrections](BEST_CORRECTION.md)

**One fixed extra correction can keep two channels measurable through a calculation of arbitrary depth. The simplest version has a sharp scale threshold of (√5−1)/2.** The value comes from two particular operations. It is absent from other valid choices and does not select a universal scale for numbers.

## The common scale problem

A packet pair (N,D) with D positive represents N/D. The [bilinear addition and multiplication gates](SCALE_PAIR.md) give the correct result, but both produce a denominator z equal to the product of their input denominators. Even a unit value can shrink to unmeasurable amplitudes. At every gate multiply both raw output channels by 2−z. Its denominator becomes

    h(z)=z(2−z)=1−(1−z)².

This is the residual-squaring step of [Newton's method for a reciprocal](https://blanchard.math.grinnell.edu/home/Research/NMWD_BlCh_preprint.pdf#page=1) with initial inverse estimate one. Here we keep both scaled coordinates. It takes a supplied constant two, one subtraction and two more ordinary products. It needs no measured quotient. Exact ratios are unchanged whenever 0<z<2.

## Locate the threshold before rounding

Suppose every input scale lies in [d,1] with 0<d≤1. Since h increases on [0,1], the least corrected scale is h(d²). Thus the interval is preserved at every depth exactly when

    h(d²)−d = d(1−d)(d²+d−1) ≥ 0.

The positive solution of d²+d=1 is 1/φ, where φ is the golden ratio. Above that boundary the successive worst lower limits increase to one in a balanced tree. Below it, identical small scales on both inputs at each level produce a decreasing sequence tending to zero. These follow from monotonicity and the only fixed points in [0,1]. At the boundary the scale stays exactly there. Iteration here counts balanced levels or repeated squaring with the required copies. The interval guarantee applies to arbitrary finite trees. It says nothing about growth of the represented values themselves.

## Which assumptions produce that number?

* Multiplying **two** scales gives the inner square. Taking three factors before the same correction changes the threshold. At 0.7 the two-factor rule increases the scale and the three-factor rule decreases it.
* The coefficient two comes from requiring a quadratic through zero with h(1)=1 and h′(1)=0. Solving these equations fixes the polynomial. If we give up that exact unit normalization, another quadratic works even on [0.3,1]. Use h(cz) with c=2/(1+0.3²), applied by multiplying both channels by c(2−cz).
* Changing the units for both coordinates changes the absolute threshold, provided the correction is retuned to the new target scale. The ratio to that scale still depends on the correction law.

The verifier runs 162 rational packet programs and a separate high-precision recurrence. The independent check changes coefficients and gate arity. Decimal outputs displayed as zero are rounded. The factorization gives the mathematical boundary. The correction spends extra operations and history. [Stabilizing the common scale](NOISY_SCALE.md) cannot repair errors already present in the ratio.
