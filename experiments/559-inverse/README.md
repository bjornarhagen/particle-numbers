# 559 · How many samples reveal the launch?

**128 complex readings can identify 32
unknown windings among 65,536 choices**
if they have different remainders upon
division by 64. The sensors need accurate
positions and a common phase reference.
Allow two windings per remainder and
**different two-mode waves can look
identical** on every selected site.

We can trade readings for precision and
prove the exact noise threshold on these
grids. The result comes from sparse Fourier
analysis. [Lawlor, Wang and Christlieb](https://arxiv.org/abs/1207.6368)
identify isolated frequencies from shifted
samples. [Christlieb, Lawlor and Wang](https://arxiv.org/abs/1304.4517)
use shifts on several scales with noise.
Here we impose isolation, allow worst-case
bounded errors, and include reference drift.

## The measurement

Take initial data for [the damped ring](../540-tail/PLAN.md)

    u(θ) = Σ cₙ exp(inθ),   uₜ = −5u/4.

As in [546](../546-density/), these are
general launch data. Here we absorb the
scale into c and withhold the occupied
labels. We need simultaneous complex
values at launch, or repeatable preparation.
Brightness alone loses the phase even
for one winding. Neither velocity nor
nonlinear evolution is measured.

Use the [plan's model](PLAN.md#assumptions)
with N=M rᵗ labels 0,…,N−1 and at most
one per remainder modulo M. Require
A=1/M ≤ |cₙ| ≤ 2A on occupied labels
and Σ|cₙ|≤1. Their number K can be
anything from zero through M.

On grid zero, take M equally spaced
samples around the ring at 2πj/M.
For grid l=1,…,t shift every site by
2π/(M rˡ). Allow a phase drift αₗ
common to that grid, |αₗ|≤β, with
α₀=0. Also allow arbitrary complex
error of magnitude at most η per site
after rotation.

## Identify one digit at a time

Transform each grid against the same
base angles. In bin m compute

    zₗ = Σⱼ yₗⱼ exp(−2πijm/M)/M.

The geometric sum cancels all terms
except those with remainder m. Thus
in an occupied bin, before additive
errors,

    z₀ = cₙ,
    zₗ = cₙ exp(i[αₗ+2πn/(M rˡ)]).

Empty bins give zero. Each transformed
error has magnitude ≤η by averaging.
For 0≤β<π/r suppose

    η < T = A min(1/2, sin((π/r−β)/2)).

1. The occupied bins are exactly those
   with measured |z₀|>A/2. This gives
   n modulo M.
2. Suppose we know n modulo M r^(l−1).
   The r candidates modulo M rˡ give
   directions spaced by 2π/r. Take the
   nearest to the measured argument of
   zₗ times the conjugate of z₀.
3. A disk of radius η around an ideal
   value of length at least A subtends a
   half-angle of at most arcsin(η/A) at
   zero, by drawing a tangent. Thus the
   direction error including drift is at
   most β+2 arcsin(η/A)<π/r. The digit
   is correct. Repeat until n is known.

Use z₀ for the coefficient. Across all
recovered labels **combined**, the
Euclidean error is ≤η. Orthogonality
makes the sum of squares of all base
bin errors equal to the mean squared
sample error, at most η². Discarding the
empty bins can only help. This gives RMS
field error ≤η around the continuous ring,
pointwise error ≤√K η by Cauchy–Schwarz,
and RMS velocity error ≤5η/4.

## Why another reader cannot raise T

Two different inputs defeat any reader
if their error disks overlap at every
sample. Use their midpoint as the shared
observation. The [controls](controls.csv)
give two pairs within the assumptions.

* Empty versus coefficient A at label 1
  requires radius A/2.
* Use label 1 with coefficient A versus
  label 1+N/r with coefficient A exp(−iλ),
  where λ=π/r−β. On all grids except
  the last, the label shift gives a
  whole number of turns at each site.
  Thus the phase difference is −λ. On
  the last grid the shift contributes
  2π/r and we allow drifts +β on the
  first signal and −β on the second.
  The difference is now +λ. Half the
  chord is A sin(λ/2) everywhere.

The smaller radius equals T. At equality
some support is ambiguous. At β≥π/r
use equal coefficients and final drifts
±π/r. The records coincide even at η=0.
These are limits for the specified grids,
prior and error model. They allow unknown
K and phase. The occupancy example uses
K=0 versus 1.

## Two modes in one bin break the guarantee

For Q=N/M=1024 and every tested radix,
use labels 1+sN/4, s=0,1,2,3. Put
coefficients A iˢ on the first two for
one wave, and −A iˢ on the last two for
the other wave. Their difference at site
2πh/N contains the factor

    Σₛ [i^(1+h)]ˢ,    s=0,…,3.

Each h equals Qj plus zero or a power of
two. It never equals 3 modulo 4. Hence
the ratio is a fourth root of unity other
than one, and the sum vanishes. Both
waves have K=2, the same coefficient
norm and the same noiseless samples.
The full N-site RMS gap is 2A. Each bin
can even hide a four-term signal when
M≥4. The measurement cannot certify the
isolation assumption in general. Other
grids could expose the collision.

## What the saving costs

Here are the [recorded budgets](tests.csv)
for M=64, N=65,536, β=0. Use p fractional
bits and two other bits including sign per
real coordinate. Nearest rounding alone
costs at most 2^(−p)/√2 per complex sample.
We choose the smallest p putting this
below T. Only case 4 rounds the samples.

| r | Sites | T | p | Sample bits | FFT products |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 704 | .00781250 | 7 | 12,672 | 2,112 |
| 4 | 384 | .00597943 | 7 | 6,912 | 1,152 |
| 32 | 192 | .00076668 | 10 | 4,608 | 576 |
| 1,024 | 128 | .00002397 | 15 | 4,352 | 384 |

* The sample saving is real compared with
  acquiring the full grid. It exploits
  the prior. Even before amplitudes, the
  number of allowed K-label sets equals
  (M choose K) Qᴷ. For M=64, K=32,
  log₂ of that count exceeds 380 bits.
  A source that already has the list
  can simply transmit it, as in 546.
* Count products before scaling for
  radix-two transforms, including trivial
  factors. Use (t+1) M log₂ M/2 complex
  products and twice as many additions.
  A full FFT here uses 524,288 products.
  The sparse reader also takes Kt phase
  comparisons and digit updates with
  indices up to N. It can stream one
  grid at a time with O(M+K) words for
  samples, roots, coefficients and labels.
  A table of M complex roots in the sample
  format alone costs 2M(p+2) bits. The
  numerical implementation batches grids,
  uses double precision and evaluates
  angles directly. Its checker compares
  all r candidate directions per digit.
* The inequalities assume exact decoding
  arithmetic. Allow any additional absolute
  bin error by adding it to η. Budget any
  extra direction error within the margin
  π/r−β−2 arcsin(η/A). These margins can
  shrink to zero. The table prices the
  input alone. A finite decoder at fixed
  precision needs slack.
* An arbitrary position error of at most
  δ radians costs ≤(N−1)δ per sample
  since Σ|cₙ|≤1. At r=1,024 in this
  example, δ=10⁻¹⁰ already spends over
  a quarter of T in this bound. For a
  rigid shift on one grid, instead bound
  the extra phase in each occupied bin by
  (N−1)δ and add it to β, assuming exact
  base positions. A common shift of the
  entire apparatus preserves labels but
  changes the recovered phases. The
  smallest nominal offset is 2π/N even
  with few sensors.
* Direct synthesis from the K labels
  costs K times the site count in complex
  products given phases, plus the cost of
  generating phases. A physical source
  has to create rapid oscillations up to
  N−1 turns and maintain the reference.
  Knowing isolation may require controlling
  that source. No speedup over ordinary
  sparse Fourier methods follows.

## Verification

All 144 trials recovered exactly the
strong labels. The largest strong-vector
error was .99000000000023 times T to
shown precision, in the tangent tests.
The [plan](PLAN.md#trials) also specifies
alternating positioning errors, rounding,
and an extra weak mode of size .48T.
With .51T additive error this last test
still gives ≤.99T error on the original
vector. The extra mode is missed. Total
error squared includes a further (.48T)²
because the omitted label is distinct.

The [driver](inverse.py) synthesized at
the actual sample locations, then decoded
with FFTs and phase rounding. The
[checker](check.py) independently folded
the terms into bins, represented alternating
jitter by mixing opposite bins, and used
direct projections and inner products.
It agreed within one saved unit of 10⁻¹⁰.
The 96 control rows matched the analytical
predictions at the saved precision.

    python run.py 559
    python -B experiments/559-inverse/check.py --details
