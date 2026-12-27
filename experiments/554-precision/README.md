# 554 · Finite precision for choosing a peak in advance

**The causal camera works with finite
integers.** If n≤N, a uniform quantizer
with ceil(1.5 log₂N)+11 fractional bits
per height suffices. For example a ceiling
of 2³² needs 59 bits per height under
this guarantee. The full n^(−3/2) sensor
allowance remains available.

A lower bound for this way of sending
heights has the same coefficient of log₂N.
Even changing the decision algorithm and
reader cannot reduce that coefficient
with this wait list and uniform rounding.
The additive constants need not be optimal.

## What reaches the reader

Use [543's launch, gates and unknown
starting window](../543-causal/). Put

    p=ceil(1.5 log₂N)+11,    B=2ᵖ.

The measured heights define the original
window. Given an eligible start, round
each required height v once to the code
b=round(Bv), ties up. The camera uses
the codes for the first two peaks and a
pilot at 99% of the wait. It commits to
the first or second peak before inspecting
either endpoint. It then sends the chosen
code and the code measured at its partner.
No timing, bit, index or other measurement
accompanies these two p-bit integers.

The reader shares the ceiling N, scale
and algorithm. The guarantee assumes
accurate local counting and no further
channel error. Gate detection and finding
a continuous maximum are still separate
analog tasks.

## Turn a height into an integer coordinate

Write R=5/2, T=πR/2, F=exp(−T/2). Define
x(v)=−2 log(v/F). We compute Y so that
πY/B approximates x(v). For b/B use

    t=(B−8b)/(B+8b),
    −2 log(b/B) = 4 atanh(t)+12 atanh(1/3),
    π = 4[atan(1/2)+atan(1/3)].

Apply [the planned recurrence](PLAN.md#finite-coordinates-and-tests)
at W=p+ceil(log₂ p)+10 fractional bits,
G=2ᵂ. It uses p terms of each series,
a fixed integer point and floor division
after the indicated operations. Thus
both ends compute the same Y even on
arithmetic boundaries.

All codes used here have .1<b/B<.16 by
the window and [534's bounds](../534-timing/README.md#peak-heights-through-time-45).
For the first two heights this holds
before setting the wait. The time check
below ensures it holds at the later
measurements. Every argument has magnitude
at most .5, including after flooring
to the G grid. A power recurrence error
in units of 1/G grows by at most a factor
1/4 plus two, for argument and product
rounding together. It starts below one
and stays below four. The sum error
including term divisions is below 5p/G
before the tail. Since G≤B² and p≥46,
the tail costs below another 1/G by
geometric summation.

The numerator and denominator C/G and
P/G approximating −2 log(b/B) and π
therefore cost at most 96p/G and 48p/G.
Both denominators exceed three, and the
exact log numerator is below five. The
ratio error is below 60p/G. Subtracting
5/4 and rounding to the grid of step 1/B
costs at most another .5/B. Including
the original height rounding, which costs
at most 10/B after the log, gives

    |πY/B−x(v)| < 12/B.

## Decision tests and ties

Use [543's two branches](../543-causal/README.md#why-one-committed-start-works)
with πY/B as the coordinate throughout.
The adjacent-gap estimate squared is
B/(Y₁−Y₀). The pilot and final estimates
are LB/(Y_L−Y₀) and mₕB/(Y′−Y).
Use the largest threshold at or below
the adjacent estimate, defaulting to zero.
All comparisons after that are strict just
as in 543. For the angular part of each
joint cut use the rational upper bound

    A=355/113,    π < A < π+10⁻⁶,
    A |rY/B+N′/2−I|

for trial speed r, count N′ and index
I. The frequency part is unchanged.
The nearest-index tie convention is
irrelevant when the joint cut passes
because all angular caps are below π/2.

Only labels with uₕ²≤N and counts between
10⁷ and N need consideration. In the
camera's wider danger test we can still
check the higher label even if it exceeds
that range. An unnecessary warning is safe
by the same argument as a necessary one.
There are at most two counts to test per
label. The largest frequency half-width
is .361, below the spacing .4. Thus it
suffices to try the two integers bracketing
Rr. Where two labels survive at the reader
the larger label wins exactly when its
index is even.


### Why the bounds survive full sensor noise

For k=n/R, the added error in x times
k√k is below 12/(2048 R^(3/2)). At a
peak through time t the relative sensor
and peak errors combined, times k√k,
are bounded by

    a=.001+exp(t/2)/3.95.

Indeed 2/√k≤.001 and R^(3/2)>3.95.
Adding the digital error after the log
gives an overall scaled bound

    2a/(1−a/(4·10⁶·2000))+12/(2048·3.95).

For t=4,4.135,4.32,4.5 this is below
3.78,4.05,4.42,4.84 respectively, the
same constants used in 543. Thus for the
first gap [531's spacing estimate](../531-pilot/README.md#the-window-and-the-wait)
still puts its square-root estimate within
1.5 of √k. It is below √N so the label
cutoff keeps the true wait. The starting
**centers** obey the original time bounds
since the physical window was not retested
after rounding. The last swing therefore
ends before 4.5 and all four bounds apply.

The actual pilot and true-label estimates
then satisfy the same speed and phase
bounds as [543](../543-causal/README.md#guarantees-for-the-true-label).
Changing the angular factor costs below
10⁻⁶ on a true candidate, since the
absolute unscaled residual is below one.
This still fits each joint cap. A passing
candidate under the tighter angular cut
passes the original one. The common-start
cancellation in the pilot proof holds
because the same b always gives the same Y.

In testing a possible higher competitor,
use |AY₀/B|<.120001 by the raw window and
the coordinate bound. Thus an even winner
at the first endpoint passes the warning
test since

    .925+(1.2772585+.120001)·.0501 < .996.

In the contradictory second-endpoint test,
the angular motion error is still below
.0235 with .120001 replacing .12. The
remaining separation arguments can use
π since A>π. Thus neither the input ties
nor exact equalities on subsequent cutoffs
need an unresolved numerical comparison.

## Why the precision exponent is necessary

Let N≥2·10⁷. Keep the same wait list
mₕ=663300·3ʰ with uₕ²≤N but allow **any**
choice among those waits and starts 0,1.
Give the camera all the information it
wants before choosing, even the answer.
Suppose it can report only the two measured
heights, each rounded to a uniform grid
with spacing 1/B, B=2ᵖ. We now allow p
to vary independently of the upper bound.

For each even n in [N/2,N] take the pure
wave, first peak H=n/2, and prescribe at
offset l the height

    v_l(n)=F exp[−πR l/(2n)].

The largest allowed wait is below 490√N.
For h≥1 use mₕ=1989900(uₕ+10)/4110.
The bound also holds at h=0.
Thus H+mₕ+1<n since 490√N+1<N/4.
These center dampings are simultaneously
feasible by [536's pure peak estimate](../536-visibility/README.md#from-peak-bounds-to-visibility),
whose relative bound 26/n² fits the
sensor allowance. Hold each required
offset constant on the bright portion
and join through each dark gap. A peak
below the gate can only remove an option,
so we count even those heights as available.

For a fixed start i and wait m, both
coordinates are nondecreasing with n.
Each v_l has total variation at most
FπR l/(2N)<.56l/N, by bounding the
derivative with respect to 1/n. A rounded
coordinate can advance by at most
1+.56Bl/N ticks. As n increases, every
change in the rounded pair advances at
least one tick. Thus the whole path holds
at most

    3+.56B(m+2i)/N

different pairs. Sum over the two starts
and all waits. There are at most √N waits,
and geometric summation gives
Σ mₕ < 735√N. The total number of messages
is below

    6√N+825B/√N.

There are at least N/4−1 different counts.
If B≤N^(3/2)/4096 there are too few
messages. Therefore p>1.5 log₂N−12.
This restriction concerns the resolution
of each uniformly rounded height. It is
not a lower bound for arbitrary codes,
nonuniform quantizers or other wait lists.


## Memory and arithmetic

* The camera can retain two p-bit starting
  codes and one p-bit pilot. After commitment
  the other start and pilot can be discarded.
  The transmission uses 2p bits, plus a
  shared convention for the ceiling and
  encoding. The counter through m+1 fits
  in ceil(log₂(490√N+2)) bits.
* No list of pilots or precomputed table
  of phases or waves is needed. The two
  constants P and 12S(1/3,1) can be
  computed once in O(p) integer operations.
  Each coordinate costs p series steps.
* The recurrence's largest three-factor
  product has magnitude ≤G³. The sums
  have magnitude below 2G. Forming a
  coordinate numerator costs less than
  128GB. Labels can be generated by
  repeatedly multiplying the geometric
  terms by three. In a test with denominator
  d and steps l, the speed numerator lB
  is below B² since even 3m<1470√N<B.
  Here 0<d<2B and |Y|<B. The index uses
  (2lY+N′d)/(2d), so even the intermediate
  products with the rounded index cost
  less than 16B³. Clearing denominators
  in the cuts uses factors under 2³⁶.
  A conservative signed width of 4W+32
  bits covers these operations and the
  ceiling calculation.
* Use a constant number of such registers
  with looped integer powers, retaining at
  most two surviving answers. There are
  O(log N) labels. Schoolbook products and
  divisions give O((log N)³) bit operations
  for the decision and readout, excluding
  counting and acquiring the wave. The
  counter still advances O(√n) times after
  the unknown start, and observation begins
  at launch.

These are implementation bounds. Python
object storage and the independent rational
test machinery are not charged as compact
camera registers.

## Checks

The [840 tests](tests.csv) put the readings
on and immediately beside exact grid ties.
The shift from each nominal sensor report
costs at most 5/(8B). Combined with .99
of the original allowance and the phase
center approximation, the cost stays below
one allowance, as the independent peak
enclosures also confirm. All tests returned
the true label, count and selected index.
The second start was used 135 times. All
sign reversals switched the label on the
specified count thresholds.

The [six controls](controls.csv) each found
three different counts with the same four
coarse readings at a shared ideal wait.
For example at N=2³² and p=36, start at
3,221,225,472 turns or add two or four.
With m=5,969,700 the integer codes in
all three cases are

    9645941479, 9645941467, 9575996502, 9575996491.

There are only two pairs for three counts.
With p=59 the finite camera separated all
three. The controls hold the ideal wait
fixed for the coarse comparison. The
lower bound allows arbitrary wait choices
from the list.

The [driver](precision.py) evaluates the
cuts by integer cross multiplication. The
[checker](check.py) uses exact rational
comparisons on the same specified grid.
The two use 539's independent decimal and
binary methods to generate and verify the
wave inputs. The quantizer ties themselves
are rational constructions. The checker
also verifies the perturbation margins and
the previously derived peak enclosures.

    python run.py 554
    python -B experiments/554-precision/check.py --details
