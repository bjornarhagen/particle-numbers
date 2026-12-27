# 549 · The cubic wave computes a convolution

**Two lists of signed digits can interact
to write their convolution into empty
frequencies.** The multiplication takes
place in the existing ring equation.
Loading the lists and reading the answers
require substantial work. In particular,
doubling the list length costs six more
fractional bits in our sufficient guarantee.

For example (1,−1) and (1,1) should give
(1,0,−1). The middle entry vanishes
because 1·1 and −1·1 cancel. All the
entries appear during one short interval.
The construction needs a coherent reference
and a **complex field probe**.

This is related to [Pepper and colleagues'
four-wave mixing method](https://doi.org/10.1364/OL.3.000007)
for spatial convolution in nonlinear optics.
Their optical system uses a lens. Here we
prove an integer readout guarantee for
[the project's damped equation](../540-tail/PLAN.md)
with a different launch. No physical
implementation is assumed.

## Putting the multiplication into the dynamics

With x=(5/2)θ, put eₙ=exp(inθ). For
L≥2 load length-L lists a,b with entries
in {−1,0,1}. Use zero outside their ranges.

    uₜₜ = uₓₓ + u − uₜ/2 − |u|²u,
    f = 1 + Σ (aⱼ e₂L₊ⱼ + bⱼ e₈L₊ⱼ)/L,
    u(0)=f,    uₜ(0)=−5f/4.

The two occupied bands start at 2L and
8L. The constant reference supplies the
third factor of the cubic. Its frequencies
add as i+j−k from f f conjugate(f).
Ignore offsets within each band for the
moment. The possible band origins in
units of L are

    −8, −6, −4, −2, 0, 2, 4, 6, 8, 10, 14, 16.

Any offset lies between −(L−1) and
2(L−1). Therefore only origin 10 can
reach 10L through 12L−2. It requires
2+8−0 in either order. At frequency
10L+r the initial acceleration is

    −2 Cᵣ/L²,    Cᵣ=Σ aⱼ bᵣ₋ⱼ.

All linear terms are absent there. The
reader projects the field onto this
frequency at a **positive** time and
rescales. It does not multiply any two
unknown readings.

## Why the answers survive to the reading

Set h=1/(128L²), G=h²/L², M=32L. Use
one simultaneous measurement near h
at nominal angles θⱼ=2πj/M. Report the
nearest integer to

    Dᵣ = −Re meanⱼ (yⱼ exp(−i(10L+r)θⱼ)) / G.

We show |Dᵣ−Cᵣ|<.45 with **all four**
error allowances in the [plan](PLAN.md).
This part is analytical and applies also
between the tested sizes.

### A uniform bound on the unmeasured modes

Use [540's Fourier norm](../540-tail/README.md#equation-and-norms),
the sum of absolute coefficients. It
bounds pointwise values and products
cost at most the product of the norms.
Set U=exp(t/4)u and

    H(U,t)=(17/16)U−exp(−t/2)|U|²U.

Let A(t),S(t) act diagonally at mode n by
cos(ωt), sin(ωt)/ω, respectively, with
ω=n/(5/2) and the continuous value t at
zero for S. Their norm bounds are 1,t.
For the ideal launch U′(0)=−f, giving

    U(t)=(A(t)−S(t))f + ∫₀ᵗ S(t−s) H(U(s),s) ds.

For 0≤t≤.01 the integral equation is
contractive on the closed ball of radius
four in the uniform-in-time Fourier norm.
Indeed ‖f‖≤3, and H has norm below 69 and
Lipschitz constant below 50 there. Use
3(1+t)+69t²/2<4 and 50t²/2<1. This
also supplies the solution for the small
perturbations below. The integral formula
defines a mild solution for rough errors.

Since launch frequencies obey |ω|≤3.6L,
using |1−cos z|≤z²/2 gives

    ‖U(t)−f‖ ≤ 3t + 54 L² t².

Comparing the cubic to the one at f costs
at most (4²+4·3+3²)‖U−f‖. Including the
linear term and change of exponential,

    ‖H(U(s),s)−H(f,0)‖
      ≤ 40‖U(s)−f‖ + 27s/2
      ≤ 134s + 2160 L² s².

For H(f,0) itself the norm is below 31
and |ω|≤7.2L. Replacing S(z) by z on this
term costs at most 268 L² z³ by the sine
remainder. Integrating the two errors,

    ‖U(t)−(A(t)−S(t))f−t² H(f,0)/2‖
      ≤ (134/6)t³ + (2160/12+268/4)L² t⁴
      < 23t³ + 248 L² t⁴           for t>0.

On the ideal grid a projection at k
adds all coefficients at k modulo M.
The displayed leading terms have support
between −9L and 18L. Only the desired k
in this range can contribute to each
target. All aliasing from the remainder
is included in its norm. This avoids
assuming that the nonlinear wave stays
in its starting band.

### Error budget

* Take |t/h−1|≤1/(128L) and γ=1.008.
  The projected remainder in units of G
  is below 23γ³/128+248γ⁴/128²<.20.
  The leading answer is multiplied by
  exp(−t/4)(t/h)². Since |Cᵣ|≤L its
  error is at most (1+γ)/128+γ³/(512L)
  which is below .018.
* Allow errors in the initial u and uₜ
  with combined Fourier norm ≤G/32.
  For U the velocity error includes
  one quarter of the position error.
  The free part changes by at most
  (1+1.25t)G/32, leaving the same ball
  invariant. Dividing by 1−50t²/2 gives
  total change below G/16, at all sites.
* In the ideal solution ‖∂θ U‖≤28L.
  Indeed ‖∂θ f‖≤27L and the same integral
  estimate gives 27L(1+t)/(1−50t²/2).
  This bound also follows by applying
  the estimate to translated launches.
  Moving each site by at most G/(1024L)
  thus costs at most 28G/1024. Compare
  the perturbed wave with the ideal wave
  at the moved sites first. No derivative
  bound on the launch errors is needed.
* A final complex error of at most G/8
  at each site contributes at most 1/8
  after projection and division by G.

In units of the decoded integer these sum
to less than .20+.018+1/16+28/1024+1/8,
below .45. Every step after measurement
uses exact arithmetic in this guarantee.

## Where the reader breaks

The [60 trials](tests.csv) recovered all
1,428 output integers. The largest error
before rounding was about .166812, in the
length-two example with the ternary inputs
and negative sign. The trials move sites
together and use particular coherent
errors. The proof permits independent
site errors within the stated bounds.

Both [control inputs](controls.csv) have
just a one in position zero. The first
output should be one at every length.

* Removing the reference or the entire
  cubic interaction gave zero. So did a
  measurement error of 3G/4 in that mode.
* With 16L samples the reader gave two.
  The cubic also creates mode −6L from
  2L+0−8L in either order. These samples
  add it to 10L with exactly the same
  leading coefficient.
* With 24 fractional bits the reported
  answer went far outside the possible
  range. A range check could reject those
  answers, but the zero at L=4 would pass.

| L | Sites | Sufficient fractional bits | First at 24 bits |
| ---: | ---: | ---: | ---: |
| 2 | 64 | 23 | 1 |
| 4 | 128 | 29 | 0 |
| 8 | 256 | 35 | −5 |
| 16 | 512 | 41 | 1,443 |
| 32 | 1,024 | 47 | −9,374 |

These are numerical outcomes for one
reader. They give no lower bound on the
precision of all possible wave computers.

## What the operation costs

With nearest rounding to p fractional
bits per real component the maximum
complex error is 2^(−p)/√2. If rounding
uses the whole measurement allowance,
then for powers of two L the least p
meeting this worst-case test is
17+6 log₂ L. This scale comes directly
from G=1/(16,384 L⁶). The useful signal
shrinks because each input is divided
by L and acceleration accumulates for
a time of order 1/L².

At L=32 the waiting time is 2⁻¹⁷ in
equation units. The position allowance
is only 2⁻⁵⁹ radians. Storing the readings
at 47 fractional bits with three further
bits including sign costs 102,400 bits.
The two ternary inputs take 128 bits at
two bits per digit. Loading up to 65
modes with the stated total precision,
setting velocities, measuring phases
and calibrating the clock are additional
requirements.

* Ordinary direct convolution needs L²
  small integer products and additions
  into 2L−1 sums of magnitude at most L.
  Here the products are just signs and
  zeros. At L=32 there are 1,024 products.
* A zero-padded ordinary FFT route uses
  3L log₂(2L)+2L complex products before
  scaling, 640 at L=32. This count
  excludes finite precision analysis and
  the cost of roots and additions.
* One FFT on the M readings already costs
  5,120 complex products at L=32 under
  the same convention. Direct projection
  costs M(2L−1). Generating sampled launch
  values from the input modes can take a
  further FFT. An M-entry phase table
  takes another M complex values if used.
  The actual wave simulation also stores
  positions and velocities and evaluates
  the force repeatedly.

Thus the result identifies a computation
performed by the equation. The comparison
supplies no speedup or memory advantage.
Another limitation is that convolution
alone cannot reconstruct both inputs.
For instance swapping them keeps the
entire answer unchanged.

## Two numerical routes

The [driver](mixing.py) uses 64L Fourier
sites and forms the local cubic in space.
It integrates with two then four RK4
steps. The [checker](check.py) builds
the time series through degrees four
then six in Fourier space, multiplying
series without wrapping modes. Both
sum aliases for the measured projection.
In the rounding control they materialize
the raw field before rounding. The checker
uses the 32 distinct sites in one period
there.

The largest changes in the smooth scores
were below 9.3·10⁻⁹ and 2.55·10⁻⁷,
respectively. In the rounding control both
refinements preserved the decoded integers.
All displayed cells matched across methods.
These are convergence checks. The general
error guarantee comes from the continuum
argument above.

    python run.py 549
    python -B experiments/549-mixing/check.py --details
