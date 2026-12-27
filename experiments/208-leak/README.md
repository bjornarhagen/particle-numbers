# 208 · Extra turns invisible to a clock

**An arbitrarily faint collection of unseen frequencies can hide
any multiple of eight extra turns from the clock of [204](../204-current/).**
Even perfect density images at every angle and every tick can
agree. A bound on the angular derivative of that unseen part
can protect the measurement. The two conclusions fit together
because the hidden turns require a steep change in phase.

The examples use a pure wave on the [free ring](../201-movies/).
The positive result below also allows a small cubic interaction.
These are tests of equations and a camera model. We have no
observations of an atomic gas here.

## Where the extra turns go

Take A or B from 204. Use z=exp(iθ). The coefficients of the
angular waves z⁻³,z⁻¹,z,z³ are as follows.

| Wave | Coefficients, divided by √50 | Initial winding | After adding eight turns |
| --- | --- | ---: | ---: |
| A | 6,3,2,1 | −3 | +5 |
| B | 2,1,6,3 | +1 | +9 |

To add eight turns multiply by

    (r−z⁸)/(1−r z⁸),       0<r<1.

The numerator winds eight times while the denominator winds
zero times. They have equal magnitude everywhere. As r approaches
one, the ratio is close to one almost everywhere, but still goes
all the way around near each of the eight solutions of z⁸=1.

Expanding the denominator gives one copy of the original wave
with amplitude r and new copies shifted up by 8,16,24,… modes.
The root mean square amplitude outside the original four modes
is δ=√(1−r²). We can make it as small as we please.

The free ring gives mode m a phase −m²τ. At each multiple of
π/16 the shifted copies recombine to give the original evolved
wave times a rotated version of the same ratio. Thus A and
its modified version have identical density everywhere, and
so do B and its modified version. At **π/32**, halfway between
ticks, the intensity at angle zero differs for every r tested.
The [control calculation](controls.csv) checks this even at
r=1−2⁻⁶¹.

[The proof](PLAN.md#hide-whole-turns-from-the-clocks) allows
either sign and any multiple of eight. Using 56 turns hides
the change simultaneously at every tick of clocks spaced π/7,
π/8 and π/16. Any finite set of rational multiples of π can be
fooled by choosing the shift large enough. If we average over
13 angular bins, even at **arbitrary times**, the largest
difference in any bin is bounded by 26(δ+δ²). Thus no fixed
positive camera tolerance can rule out these examples using a
bound on δ alone.

## What would protect the measurement?

Let Γ be the root mean square angular derivative of the extra
modes at the initial time. For the eight-turn example δΓ
approaches 8√2 as δ shrinks to zero. This growth matters. For
an arbitrary unseen part χ, the largest possible value of
|χ|² is bounded by

    δ² + 2πδΓ.

A small enough right side keeps χ from canceling the visible
wave anywhere if its initial density has a known positive
minimum. Interpolating from zero extra amplitude to the full
amplitude then preserves the winding. Thus near either reference
a change of winding as δ shrinks requires Γ to grow at least
like 1/δ. The construction attains this order. The best constant
is open. A **single** unseen frequency has maximum amplitude
exactly δ, however fast it oscillates.

## A tolerance test with weak interaction

Use the dimensionless equation i ψ_τ = −ψ″ + g |ψ|² ψ and a
smooth wave of mean density one. Take the [camera of 204](../204-current/#testing-a-camera-model)
with the stated measurement errors, including clock uncertainty,
finite exposures and rotations. Use images at nominal times
0,π/16,3π/16. Check these conditions.

1. Initially δ≤1/65,536 and either δΓ≤1/26 or at most 2³⁰
   frequencies outside the four original ones are occupied.
   Either condition bounds the sum of their absolute coefficients
   by 1/2.
2. The coupling is constant with 0≤g≤1/16,384.
3. Each corrected density coefficient at frequencies 2,4,6 of
   each image is within .00218 of the corresponding ideal free
   reference coefficient. Compare the complex numbers, including
   their phases.

Then the initial winding is −3 near A and +1 near B. Condition 3
is a slightly rounded comparison at the largest allowed errors.
The exact sufficient tolerance there is half the value of
`epsilon` in [the table](margins.csv).

The interaction and unseen frequencies cause an additional density
error. The [derivation](PLAN.md#a-bound-that-also-controls-weak-interactions)
uses the sum of absolute Fourier coefficients to control that
error over the three exposures. It then applies the odd-winding
test of 204 to the **normalized projection** onto the four modes.
The full wave need not have odd winding under the mode assumptions
alone. The bound on χ allows us to restore the extra modes without
changing the integer.

At δ=1/65,536 and the largest stated coupling the bounds on
winding error for those projections are about 1.35 and 1.18.
Both are below two, as required. Doubling the coupling and
increasing the image tolerance to half the corresponding
`epsilon` gives about 2.03 and 1.77. Only B keeps this guarantee.
We found a limitation of the estimate. We have no example of
a wrong prediction from that change alone.

[195](../195-bands/) also asks how concentrated a small error can
be. There the error is an initial velocity change and the issue
is how many zeros a damped wave creates later. Here the question
is how many turns were present at the start.

[leak.py](leak.py) computes [60 clock cases](aliases.csv), 16
controls and 96 error comparisons. [check.py](check.py) verifies
the phases by a full period in the copy index, then checks
the exposure and winding estimates with rational arithmetic.
In the controls, shift rows store the rational and √2 parts of
the off-clock density difference and its sign. The last six rows
compare camera and Fourier bounds. Regenerate with
`python run.py 208` and verify with
`python -B experiments/208-leak/check.py --details`.
