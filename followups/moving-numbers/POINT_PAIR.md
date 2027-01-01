# Even a point at the exact crossing can be ambiguous

Experimental · [Ideal criterion](SIMPLE_ZERO.md) · [Full series bound](SENDER_GAP.md) · [Sign bracket](point_pair.py) · [Integration check](point_pair_check.py)

**Two pairs of nonnegative input pulses with different positive area products give exactly the same velocity at the designated point.** This example uses the smooth carrier that succeeds at that point in the mixed derivative experiment. The failure comes from higher powers of the inputs in the complete equations. It applies to arbitrary real values and one unassisted point reading.

## Explicit inputs

Use the [signed carrier](SIMPLE_ZERO.md) at s=1/2 and ε=1/4096. At the crossing f=1, F=0, and the integral J of F is −1/32. On each local unit slot use φ(t)=16t²(1−t)², extended by zero. Prepare g=φ/4 and compare

    h₁(t) = φ(t)/4
    h₂(t) = v φ(2t)/2,      v=1+βε².

The second pulse is confined to the first half of its slot. Its width is halved and its height almost doubled. The two unmodified areas are M=2/15. The cubic integral C of g equals 16/3003. The cubic integrals of the two second pulses are C and 4v³C. Both preparations meet the common unit amplitude and slope-five bounds throughout the interval used below. In particular the derivative of φ(2t)/2 has the same maximum magnitude as φ′.

## Opposite signs

By the [fourth-order formula](MOMENTS.md), the difference in p₂ for the narrow minus the broad input, divided by ε⁴, is

    M²β/16 − M⁴(v+v³−2)/1536 − J M C(v+4v³−2)/512 + remainder.

For each preparation the [higher terms](SENDER_GAP.md) cost at most 0.087 ε⁶ before the division. The difference thus has remainder at most 0.174 ε². Put β₀=3JC/(32M), approximately −0.00011707. This choice would cancel the retained expression if v in the correction terms were replaced by one.

At β=2β₀ the exact retained expression is below −1.30 × 10⁻⁷. At β=β₀/2 it is above 6.50 × 10⁻⁸. The remainder is below 1.04 × 10⁻⁸. Continuous dependence on β therefore gives a value strictly between them with identical point readings. The two positive area products differ by more than 6.20 × 10⁻¹⁴.

No rule receiving only that one real value can always give the exact product. A rounded integer can still be correct, since the input alphabet and target error then have a positive spacing. The example does not decide whether another observation can recover arbitrary real products.
