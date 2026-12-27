# 192 · Small changes can create many zeros while keeping the final turn

**Every odd positive number of simple spacetime zeros is possible, arbitrarily close in RMS velocity to the single crossing of [183](../183-slips/).** The final winding is still −1 and remains there. The new velocity is smooth, imaginary and odd. The initial field stays exactly one.

This is a construction for a continuous ring of length 8π. It uses two increasingly narrow pulses. Their height need not shrink when their width shrinks, and their derivatives can become very large. An error bound on the root mean square across the whole ring allows this. Controlling the maximum change gives a different question, as in [189](../189-perturb/).

## How to put extra zeros near one crossing

The original event is at position zero at time t₀, about 4.8707084491. A wave of speed one arriving there from either direction started at position ±t₀. Put a short velocity pulse around each of those positions. The two pulses together give the intended profile near their meeting point.

At width h the RMS velocity change is of order √h. The imaginary field can move by order h, enough to change the shape in a neighborhood of width h. The real field moves by at most order h². The reason is that the freely traveling field change is purely imaginary and localized. Its integrated magnitude in space is of order h². Only the nonlinear correction reaches the real part.

Near the old event, for each nearby position x, the real field has a unique time of crossing zero. Follow this time as x changes. On that curve a zero of the imaginary part is a zero of the entire field. Measuring x in units of h and dividing the imaginary field by h gives the limiting curve

    g(z) = s z − d F(z),       z=x/h,
    s=Im u_x(t₀,0),           d=exp(−t₀/4).

The function F specifies the pulses through its derivative. It can make g have 2N+1 simple roots for any chosen N. The [proof](PLAN.md#count-every-zero) controls the curve and its first derivative, so each simple root gives one true zero at sufficiently small h. It confines every zero to this scaled neighborhood. The earlier energy proof of [156](../156-persist/) excludes all later losses of winding.

There are N positive and N+1 negative orientations. **This counts spacetime points.** Reflection pairs at opposite positions have equal times and equal signs. The sum is always −1. The proof does not assign an order to different pairs or to the central zero. See [194](../194-order/) for a separate construction that separates the times.

## An example with explicit bounds

Take F(z)=a z exp(−z²/(1−z²)) for |z|<1 and zero outside. Here a scales the primitive. The [inequalities](scales.csv) and [interval tests](roots.csv) give the following [counts](counts.csv) for every 0<h≤2⁻³⁴⁴.

| a | Number of zeros | Range of the two outer positions in units of h, absolute value |
|---|---:|---|
| −1, 0, 1/4, 2/5 | 1 | None |
| 21/50 | 3 | 19/128 to 25/128 |
| 1/2 | 3 | 13/32 to 27/64 |
| 1 | 3 | 175/256 to 177/256 |
| 2 | 3 | 25/32 to 201/256 |

At a=1 the central zero has positive orientation. The two outer zeros each have negative orientation. At a=−1 the only zero has negative orientation. In the limiting curve the central slope is s−ad. This explains the sensitivity to the sign and strength of a.

The width is a very conservative mathematical allowance. The proof centers the pulses using the **true** t₀. Its ten displayed decimals cannot locate a feature that narrow. A fixed rounding error overwhelms the intended width as h shrinks. The limiting construction also works if the placement error divided by h tends to zero. The explicit bounds here use exact placement. No sampled wave trajectory was used to certify these extra zeros.

## Verification

Require full verification of [156](../156-persist/) and [183](../183-slips/) first. Reproduce with `python run.py 192`, then `python experiments/192-ripples/check.py --details`. Both implementations agree on the explicit inequalities and the 256 intervals for each a. They also agree on the root signs in the general construction for N=0 through 12 and N=32. The [driver](ripples.py) uses a product rule at each root. The [checker](check.py) expands and differentiates the numerator. Arbitrary N and all sufficiently small h rely on the analytic argument.
