# 506 · How far apart for the phase comparison?

**65.41° suffices. At 64.24° or less the
phase comparison can lose the true count.**
This is a limit on one particular use of four
heights. The camera readings can contain more
information.

Keep [500's observation](../500-placement/).
Each camera stores the heights on either side
of a golden brightness marker, from ten million
turns upward. Use the spacing at one camera to
get at most two adjacent candidate counts.
Align the estimates of where the marker lies
between returns, then take their mean g.

The candidates predict phases β≈1.20 radians
apart modulo π. Keep the one whose prediction
is strictly within β/2 of πg, allowing shifts
by whole multiples of π. This replaces .584
in the original rule.

## Two different conclusions

| Separation | What the bound establishes |
| --- | --- |
| 65.41° through 180° | The true phase always passes. Only one candidate can pass. |
| 65° | Open. The upper bound exceeded the target by about .00164 radians. |
| 64.24° and below | A smooth launch can make the phase test reject the true count. |

Our forecast at 65° missed. The [upper bound](tests.csv)
there leaves open what really happens. At
65.41° it clears the target by over .0000074
radians including the error budget.

At 64° the [example](controls.csv) shifts the
average by about .60094 radians, past the cutoff
of about .59999. The true count fails the test.
We have **not** inferred which other candidate,
if any, the rule would return.

By tuning the amplitude separately we can also
make 1,134,903,170 and 1,134,903,171 turns give
exactly the same g modulo one, even with perfect
measurements. The first count is Fibonacci.
This follows by [continuity](PLAN.md#a-common-phase-on-adjacent-counts).
Their height spacings need not agree. A rule
using more of the spacing information might
still recover the count.

## Why moving the sites helps

A camera gets a shift from the part of the
starting ripple between the points feeding
its two incoming waves. Bringing the cameras
closer lets those intervals overlap more.
A ripple needs room to compensate for its
rise elsewhere around the ring. The slope
and its rate of change are both limited.
We used the third and fourth derivative
limits of the unit phase as well.

[Inequality (1)](PLAN.md#a-bound-on-all-larger-separations-at-once)
turns any bound for a single running integral
into a guarantee at all larger separations up
to the point where the two intervals separate.
The bound of 500 handles the rest. The
[integral inequality](PLAN.md#certifying-an-upper-bound-without-sampling-launches)
holds for every permitted ripple. The numerical
search only chooses its weights.

## How to check the upper certificate

The [two integer vectors](separation.py) specify
the witnesses. For the first, divide by 10¹⁰.
Read λ, then 52 coefficients z₀ through z₅₁,
then 51 interior values of Q. Put z₋₁=−z₀,
z₅₂=−z₅₁ and Q₀=Q₅₂=0.

Take P=0. Use 52 cells of physical width .1
starting at v−3. On cell j with local variable
u from 0 to 1 put

    K=(zⱼ₋₁+zⱼ)/2+(zⱼ−zⱼ₋₁)u+(zⱼ₋₁−2zⱼ+zⱼ₊₁)u²/2.

Adjacent values and first derivatives agree.
Set Q by requiring Q′+K constant on each cell
and matching the specified endpoint values.
Here primes refer to **physical** distance.
Outside these cells K and Q vanish. Add
20(|z₀|+|z₅₁|) for the jumps of K′.

We explored weights by iteratively reweighted
least squares with three integration points per
cell, varying cell sizes and support. We also
tried nonzero P. For the retained vector we
used 1,900 iterations at 65.5°, with the absolute
value of a residual r approximated by
√(r²+δ²), δ=max(10⁻⁸,.15 exp(−i/100)) at
iteration i starting at zero. We rounded the
coefficients before verifying them. The weights
move with v for each checked placement.

The rigorous bound on an integral of an absolute
polynomial uses 32 equal subintervals per cell.
Integrate the Bernstein basis times the absolute
coefficients there. The basis functions are
nonnegative with equal integrals. One program
subdivides coefficients recursively. The other
uses endpoint values and derivatives directly.

## How to check the example

The second vector gives the odd cosine coefficients
of h=4ψ′ in billionths, orders 1 through 23.
We tried several degrees numerically. We used
a logarithmic penalty at the derivative limits
and a damped iterative search at 64°, then
reduced the coefficients by a factor .9998
and rounded before verification.

As in [502](../502-pairs/), bound all amplitude
scalings by checking the Bernstein coefficients
of the phase derivatives after removing the
phase. Both programs show that each squared
coefficient length multiplied by 16 stays
below .9999. One uses Fourier products and
the other uses polynomials in cos θ. The
Fourier calculation converts cos(jθ) to a
Bernstein polynomial in t=(1+cos θ)/2 via
the real part of (√t+i√(1−t))²ʲ.

To extend the example to all smaller separations
write t=a/R, and set bⱼ=cⱼ sin(jβ), with cⱼ
the coefficients of h. The checks give

    b₁ − Σ_{j≥2} j |bⱼ| > .5.

The shift has derivative −(R/4)Σ bⱼ sin(jt)
with respect to t. Since |sin(jt)|≤j sin t on
[0,π], the derivative is negative for 0<t<π.
The example therefore gives at least the
shift at 64.24° for every closer pair. At
64.25° this particular witness falls short.

## Replay

Angles in both tables use hundredths of a
degree. The other numeric bounds use billionths.
Upper bounds round up. Example shifts and
signed margins round down. The last columns
flag proven conclusions. Zero means this
certificate is insufficient.

    python run.py 506
    python -B experiments/506-separation/check.py --details
