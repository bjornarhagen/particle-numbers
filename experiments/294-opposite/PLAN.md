# 294 · How much distortion can the odd or even test take?

On the pure ring of [291](../291-eyes/), opposite arrows agree
for even winding and point opposite ways for odd winding. Allow the
direction to turn unevenly. Write θ in radians, use unit arrows

    f(θ) = exp(i(nθ+g(θ))),      mean(g′²) ≤ B²,

and take g real, absolutely continuous and 2π-periodic. The mean
is over a full lap. This controls the root mean square variation
in turning speed. It permits large changes over short distances.
The winding n remains an integer. Supply the budget B independently.

Compare opposite points by multiplying the second arrow by the
complex conjugate of the first. Write

    R(θ) = (−1)ⁿ exp(iδ(θ)),       δ(θ) = g(θ+π)−g(θ).

Then δ(θ+π)=−δ(θ) and mean(δ′²)≤4B². Conversely every such δ
works by taking g=−δ/2. The sensors report only the comparisons.
The common phase cancels. The positions are exact.

## Prediction for any fixed set of pairs

Use m comparison angles on a semicircle, sorted and distinct.
Include the gap from the last to the first plus π. Let L be the
largest gap, in radians. Allow each **comparison angle** an error
≤η radians, 0≤η<π/2. If each original arrow has direction error
≤η/2, subtraction gives this allowance.

**Parity is guaranteed exactly when**

    B < (π−2η)/(2√(π L)).

Add one last report equal to the conjugate of the first. Lift
successive reported directions onto the real line by taking the
shorter step. Each true change in δ has magnitude at most
√(L ∫₀^π δ′²)≤2B√(π L) by Cauchy–Schwarz and π-periodicity
of δ′². Even with the two endpoint errors the step is shorter
than π under the strict bound. This recovers one consistent lift
of πn+δ plus the errors. The last error is the negative of the
first. The first and last lifted angles therefore sum to 2πn
up to a multiple of 4π. Divide by 2π and keep the parity.

For failure at equality start the semicircle at the left end of
a longest gap. Put A=π/2−η. Let δ run linearly from −A to A
inside the gap, stay at A for the rest of the semicircle, then
continue by δ(θ+π)=−δ(θ). Compare even n with this δ and odd n
with −δ. At every sample, both allow the common direction
sign(δ)π/2. The required B equals the stated boundary. The
piecewise linear function is continuous, as allowed here.

Equal spacing maximizes the boundary at √m(1/2−η/π).
For one exact pair it is 1/2. With one **real part** and
additive reading error ≤τ<1 the analogous boundary is
arccos(τ)/π. Indeed |δ|≤πB, attained at the edge of the
linear sweep. At equality a report of zero fits both parities.

## Prediction for one spatial average

Now keep a single number, the mean of Re R with additive
error of magnitude ≤τ, 0≤τ<1. This uses the whole circle.
It can be measured by interfering f with a half-lap copy,
using |f(θ)+f(θ+π)|²=2+2 Re R. Set C=mean cos δ.
The exact sign test works when C>τ for every allowed δ.
When C=τ is possible, zero fits both parities.

Use normalized integrals over 0≤t≤π/2, each multiplied by 2/π,

    K(s) = mean (1−s sin²t)^(−1/2),
    E(s) = mean (1−s sin²t)^(1/2),     U=E−(1−s)K.

There is one s in (0,1) with 2E(s)/K(s)−1=τ. The ratio decreases
continuously from one for E/K at zero to zero as K diverges
at one. Predict the sharp condition **B²<K(s)U(s)**.

Here is the derivation, using a weighted path length as in
the parallel comparison of two waves in [295](../295-match/).
Fold δ into [−π,π] by the odd function sign(y) arccos(cos y).
This preserves C and the half-lap sign change and cannot increase
derivative energy. Write [−D,D] for its range. Take r=sin²(D/2),
v(y)=√(r−sin²(y/2)). On a full circuit the path must travel from
one endpoint to the other and back. Therefore

    2B √(r−(1−C)/2) ≥ mean |δ′|v(δ)
        ≥ (1/π) ∫_{−D}^D v(y) dy = 2U(r).

The first inequality is Cauchy–Schwarz. In the last integral put
sin(y/2)=√r sin t. The identity extends to r=1 by a limit.
Differentiating the integral for 0<r<1 gives U′=K/2 since
the endpoint terms vanish and the inverse square-root
singularities are integrable. Equivalently integrate 1/(2v)
first in r from sin²(y/2) to the endpoint parameter.

At B²=K(s)U(s) we get

    C ≥ 1−2r+2U(r)²/B².

The right side has derivative −2+2K(r)U(r)/B². Its minimum
at r=s is τ. A smaller positive B gives a strictly larger
bound for r>0. For zero distortion C=1. Equality at the
boundary is realized by moving from −D to D at speed
2K(s)v(y) for r=s and reversing on the second half. Indeed
the same substitution gives half-period π and mean δ′²=4KU.
The two inequalities are equalities. This smooth pendulum
motion obeys the required sign change.

## Checks before drawing conclusions

1. In `thresholds.csv` enclose s on a grid of 10⁻¹⁰ and the
   boundary B to within 10⁻⁷ for τ=0,1/8,1/4,1/2. Predict all
   four roots below 7/8, strictly falling budgets and an exact
   reading boundary between .84 and .85 at τ=0. Predict a
   budget above .5 even at τ=1/2. Compare also with two and
   three exactly measured, equally spaced pairs at τ=0.
2. As controls, at B=.84,.85,.86 try the linear sweep of
   amplitude πB and the smooth sine δ=2√2 B sin θ. Both spend
   the full budget when g=−δ/2. The sweep gives C=sin(πB)/(πB)
   and should keep a positive sign at all three. The sine
   gives Σⱼ (−2B²)ʲ/(j!)² by Taylor expansion and the mean
   of even sine powers. Predict signs +,+,− in that order.
   Check the sine signs internally with a bounded remainder.
   At .85 we expect the worst permitted profile already allows
   ambiguity. At B=1 the sweep itself should give a tie.
3. In `controls.csv` use m=1,2,3,4,8,16,64 and η/π=0,1/16,1/4.
   Test equal spacing. Also for m≥2 use positions jπ/(2m)
   for j=0,…,m−1. Save L/π and the predicted critical B².
   Check ambiguity at equality using the sweep in a longest
   gap for n=4 and 5. Below the boundary scale that sweep
   by 999/1000. Require successful recovery for both parities
   and both overall signs of the sweep. Use alternating
   endpoint errors ±η and the two constant sequences ±η on
   the original m comparisons, always conjugating the first
   for the closing endpoint. Count all 16 trials, even when
   signs coincide. Use exact fractions of π. The clustered
   designs should all have strictly smaller boundaries.

Use standard Python in `opposite.py` and independent `check.py`.
For K the Taylor coefficient of rʲ is binom(2j,j)²/16ʲ by
binomial expansion and integration of sin²ʲ by parts. For E
divide that coefficient by 1−2j. Use 256 terms or more,
bounding each omitted tail by r²⁵⁶/(1−r) on [0,7/8].
Check by independent coefficient arithmetic and root brackets.
Reject each numerical prediction at a miss. Keep all comparisons.
Unresolved enclosures leave that case open. The numerical checks
test constants and examples. The guarantees depend on the proof.

These choices use hand estimates for the pendulum and sine
thresholds. No scored scan was run. Distinguish the costs of
one local comparison, a mean requiring full coverage, and an
ordered list requiring angular measurements and calculation.
