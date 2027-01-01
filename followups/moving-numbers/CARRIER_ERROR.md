# How accurately must the common wave be prepared?

Experimental · [Original crossing](SIMPLE_ZERO.md) · [Width test](CROSSING_WINDOW.md) · [Bounds](carrier_error.py) · [Pulse checks](carrier_error_check.py)

**An error in local height and an error in accumulated area have different effects.** A small height error enters the ordinary product directly. An area error first enters the higher relative moments through its square. A broad, level central portion makes the spatial tolerance much larger in a finite example.

Use the same signed inputs and ordinary reader as in the [single-point test](SIMPLE_ZERO.md). N≥1 is the largest allowed magnitude of an integer, ε=1/2, λ=1/64, α=1/(20N). Multiply the final negative velocity at time two by 1440000 N⁴ and round once. Let s=2−x and F(s)=∫₀ˢ f for the delivered carrier f. Allow any continuously differentiable carrier supported in [0,1] and bounded in magnitude by one. No particular polynomial is required.

## One sufficient specification

* Inside |s−1/2|≤1/(10N) keep f between 1−0.015/N² and 1.
* At the center allow |F(1/2)|≤1/(50N).
* The measurement can be any positive average of total weight one inside that interval. The absolute error of that average may reach 2 × 10⁻⁷/N⁴.

Under these simultaneous conditions every allowed integer product rounds correctly. At capacity one the interval spans one fifth of the carrier width. All times, gains and sender preparations are exact. An error in the sensor gain would consume part of the same budget as an error in height.

## Derivation

For the [mixed response](RELATIVE_SERIES.md), after dividing by λ, the leading term is f times the product of the two signed areas. Its height error after decoding is at most 0.015 because the integer product is bounded by N². Throughout the window |F|≤0.12/N.

With |Dₖ|≤3ᵏ/k! set x=9F²/64. For j≥1 the even term is bounded by xʲ/4 since the two factorials are at least 2 each. The odd term is bounded by xʲ |F|/18 since the two factorials are at least 6 and 1 and one power of 3 is absent. Thus the higher moments cost at most

    (225N²/4) x (1/4 + |F|/18) / (1−x) ≤ 0.02930.

After inserting the maximum |F|, the largest bound occurs at N=1. The [uniform reaction estimate](SIMPLE_ZERO.md) for all terms outside the mixed response uses only the bound on |f|, giving 0.163125. Instrument error costs 0.288. The sum is below 0.496. Each estimate is uniform inside the allowed window and therefore also applies to its average.

## A family and a failure

On the left half ramp from zero to −b during the first tenth, stay there until 0.3, ramp to a between 0.3 and 0.4 and stay at a until the center. Mirror the result on the other half. Each ramp uses 3t²−2t³ in its own unit coordinate. This makes f continuously differentiable. The central area is 0.15a−0.30b. Choosing b=a/2 makes it zero. An error in b up to 1/(15N) still meets the area condition.

Now keep b=a/2 but use a=1−0.7/N². Send two largest positive integers and sample exactly at the center without added error. The accumulated area is still zero, but the linear part of the measured product is N²−0.7. The full reaction can change this by no more than 0.163125. The result rounds to N²−1. A correct zero crossing alone cannot tell the receiver the scale.
