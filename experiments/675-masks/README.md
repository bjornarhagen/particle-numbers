# 675 · The same two zeros give opposite turns

**Two waves look equally bright at every position and have
equal power in every frequency. Both have winding zero. Add
the same reference to each and wait. One winds forward once,
the other backward once.** For this pair a single extra bit
settles the entire sequence of quarter-period readings.

The [selectable masks](#can-the-partner-choose-what-matters) below use a different family. They do not require equal input mode powers across sign strings or a fixed band. The [weak cubic estimate](../677-reach/proof/NOTE.md#scope-and-related-results) applies only to the two-sine sum in this first example, near its first quarter period. It does not cover masks or repeated operations.

## A calculation by hand

Use [674](../674-closure/)'s readout P and free motion U.
Supply a coherent sum followed by a wait of π/2. For s=±1 set

    Aₛ = 1/2 + i s (2 sin x + sin 2x)
    B  = 1/2
    F(A,B) = U(π/2)(A+B).

The inputs and their sum stay in the right half-plane at
launch. All three windings are zero. The two choices of A
are complex conjugates. Their sine coefficients change sign,
so each mode has the same power. The intensity of their sum
with B also agrees pointwise. Preparations use equal norms
and derivative energy. Absolute scale is immaterial for this
linear equation. An overall rotation changes nothing if
applied to both inputs together.

At t=π/2 every even mode gets factor 1 and every odd mode
gets −i. Square an even or odd integer modulo four to see why.
Thus the output is

    1 + 2s sin x + i s sin 2x.

To count turns, count crossings of the negative real axis.
The imaginary part vanishes at 0, π/2, π and 3π/2. Only one
has negative real part. For s=+1 it is 3π/2 and the curve
crosses downward, giving +1. For s=−1 it is π/2 and the
curve crosses upward, giving −1. No other point contributes.

This changes the answer under the *same* operation and partner.
There is no f(0,0) that gives both. The constant partner can
also be absorbed into the initial state. Free motion alone
already separates the sums. The cross terms in a measurement
do not require a nonlinear force between two objects.

### Can an observer recover the missing bit?

At x=π/2 the sum evolves as 1+2i s exp(−it), so its intensity is

    5 + 4s sin t.

The initial intensities agree. A reading at π/6, before the
target time, gives 7 or 3. Threshold 5 has error margin 2 in
these units. The time derivative at zero also has sign s.
This test needs a marked position, an intensity scale and
timing. A detector that only sees the initial brightness or
mode powers has no way to recover this bit. This is an
ideal passive observation. No receiver backreaction was modeled.

The full free evolution satisfies U(π)f(x)=f(x+π).
Consequently the readings at successive quarter periods are

    0, s, 0, s, 0, s, ...

No more observations are required if we store s and know
which tick is next. Starting with a zero, either answer is
possible. This proves necessity and sufficiency of one extra
bit for this pair. A previous odd tick supplies it too.
Adding the partner again is a different protocol.

### Error margin and failed explanations

At launch and every half period the radius is at least 1.
At a quarter period put y=s sin x. Either |1+2y|≥1/2, or
1/4≤|y|≤3/4. In the latter case

    |sin 2x| = 2|y|√(1−y²) ≥ √15/8 > .48.

Use the smaller endpoint of the squared expression, a concave
quadratic in y². The time derivative has magnitude at most
2+4=6. An error of 1/32 in time still leaves radius above
.29. [677](../677-reach/) also bounds a small cubic force.

Reversing the first sine alone leaves the answer unchanged.
Removing it gives zero. Removing the second sine leaves a
real curve through zero at the target time, so its winding
is **undefined**. Using j instead of j² in free propagation
preserves both initial windings and fails to separate them.
All [90 comparisons](controls.csv) met the timing prediction.
The smallest sampled output radius was .63661. In the table
the main pair has first=second=s.

### A wrong-way turn between readings

**After the planned checks**, following the motion between
the two endpoints revealed three changes. The wave ending
at +1 first went to −1. The wave ending at −1 did the
opposite. Use time as a fraction of the first quarter period.

| Time fraction, approximately | Winding for s=+1 | Winding for s=−1 |
| --- | ---: | ---: |
| From launch to .429379 | 0 | 0 |
| .429379 to .5 | −1 | +1 |
| .5 to .801562 | 0 | 0 |
| .801562 to 1 | +1 | −1 |

Exclude the three change instants. At each, the curve touches
zero and winding is undefined. The middle one is exactly
t=π/4. The following calculation checks for missed events.

    u = 1 + 2i s sin x [exp(−it) + cos x exp(−4it)]

Put p=cos(4t). To lie on the negative real axis we need
cos x=−cos t/p. Points with sin x=0 always give +1.
If p=0 there is no candidate. For the two possible signs of
sin x the real coordinates are 1±2|sin x sin(3t)/p|. Exactly
one is negative if

    G = 4(p²−cos² t) sin²(3t) − p⁴ > 0.

This condition also ensures that the candidate points exist.
At the crossing the spatial derivative of the imaginary
coordinate is −2s p sin² x. Thus the winding is s sign(p)
when G>0 and zero for G<0. When G=0 a point reaches the origin.

To count every change put r=cos² t, which decreases from
1 to 0. Then p=8r²−8r+1 and sin²(3t)=(1−r)(4r−1)².
For each interval (a/8,b/8), substitute r=(a+bv)/(8+8v)
into G and multiply by (8+8v)⁸. Here are the coefficient
signs from constant to leading power.

    (a,b)      signs
    (0,1)      ++++++---
    (1,2)      ---------
    (2,4)      --------0
    (4,6)      0++++----
    (6,8)      -------0-

By Descartes' rule of signs the first and fourth intervals
each have one root. Only their positive v values count.
The remaining intervals have none. The only endpoint root
is r=1/2. The independent checker verifies the identities
and signs by rational arithmetic, bisects the other roots,
and compares the readings at 101 evenly spaced times in
each orientation. The timing percentages are rounded.
This extra check uses the same supplied profiles and free
equation. The weak cubic estimate concerns the final window,
not the entire order of crossings.

## Can the partner choose what matters?

Now keep the same coherent sum, wait and winding. Design N
slots on half the ring. In slot j let v run from 0 to 1 and
put w=2π(3v²−2v³). Choose signs sⱼ=±1 and switches bⱼ=0,1
independently. Prepare

    A = 1/2 + i sⱼ sin w
    B = 1/2 + i bⱼ(cos w−1).

On the opposite half repeat A and conjugate B. Values and
first derivatives join at every endpoint. All windings at
launch are zero, including the sum's winding. All A profiles
have the same brightness. The initial brightness of **A+B**
can now depend on the signs. The stronger brightness match
above applies to the two-sine example.

This changes what can be seen. For example, in an enabled slot at w = π/2, A alone has intensity 1.25 for either sign. The combined launch has intensity 1 for the positive sign and 5 for the negative sign. A sufficiently detailed measurement can distinguish them before the wait. The signs need not share the mode powers of A either. The message bound below concerns a summary taken before the mask is supplied.

A repeats after π in space, so it has only even modes. The
varying part of B changes sign after π and has only odd
modes. The same phase factors as before give the following
curves at π/2.

| Slot | First half | Antipodal half |
| --- | --- | --- |
| bⱼ=0 | 1+i sⱼ sin w | 1+i sⱼ sin w |
| bⱼ=1 | cos w+i sⱼ sin w | 2−cos w+i sⱼ sin w |

Every piece begins and ends at 1. All stay at radius at least
one. Just one type of piece circles zero, the enabled slot
in the first half. Hence

    P(F(A,B)) = Σ sⱼ bⱼ.

At π it is zero again and at 3π/2 it gives the same sum.
Changing the sign of the odd phase just exchanges the two
halves. Reading only at slot endpoints returns a constant
and misses every nonzero result.

### What has to be stored?

* If B is always all-on, the count of positive signs suffices.
  There are N+1 possible answers and each occurs. A summary
  therefore needs N+1 distinct messages.
* If the summary must work for **any** later B, two distinct
  sign rows differ somewhere. Turn on just that slot, with
  the same partner for both. Their answers differ. Thus all
  2ᴺ rows need different messages. Exactly N bits suffice.
* This is a worst-case exact statement about summarizing A
  before knowing the partner. It assumes the partner itself
  remains available. The midpoint of each slot is blind
  because sin w vanishes there. With a phase reference,
  read the sign of the imaginary part at v=1/4 instead.
  Its magnitude is sin(5π/16)>.8.

### Costs and robustness

The shapes, common phase, slot alignment and clock are supplied.
The answer is a selected sum by design. A conventional signed
array and mask compute it directly in O(N) elementary steps.
The winding measurement still has to resolve the slots. The
profiles are smooth within each slot but have an infinite
Fourier tail. Their exact construction has no fixed bandwidth
budget.

Use mean-square norms with the circular average. The phase w
has |w′|≤3N and |w″|≤12N²/π. The mean squared derivative of
A+B is between two positive constants times N². In each
antipodal pair the cross term cancels, leaving
(w′)²(cos² w+bⱼ sin² w) on average, with the same nonzero
integral of the cosine term in each scaled slot. The spatial
cost grows even though the read time is constant.

For f=A+B the second derivative has norm at most 13N².
Indeed combine the two terms at opposite points in quadrature
and use (w′)²+|w″|≤13N². First derivatives match, so the
piecewise derivative bound suffices. For timing error h,

    |exp(−ij²h)−1| ≤ √(2|h|) |j|
    Σ |j fⱼ| ≤ (π/√3) ‖f″‖₂.

The second line follows by Cauchy–Schwarz with Σ 1/j²=π²/3
over nonzero signed integers. Therefore |h|≤1/(10000 N⁴)
costs less than .34 uniformly. An additional combined launch
error of .25 in summed absolute Fourier coefficients still
leaves a positive margin. These are sufficient allowances.
At exact timing the formula using only antipodes gives a
simpler robustness check. The two coefficients have magnitude
1/√2 each, so a uniform error below 1/√2 in the sum is safe.

### Verification

The [plan](PLAN.md) fixed every pair through N=5.
All [1,364 pairs](tests.csv) and all message counts agreed.
The [driver](masks.py) used antipodal values and phase
increments. The [independent check](check.py) transformed
256 samples, advanced the individual modes and counted ray
crossings. The latter works at these special times because
aliases differing by 256 have identical phase factors.
For exact slot readouts the slope at any point is bounded
by 6N. At N≤5 a sample spacing of 2π/256 therefore leaves
the entire arc less than one from its first point. Both
the arc and its chord stay in a disk missing zero. The
continuum result for all N comes from the slot formulas.

    python run.py 675
    python -B experiments/675-masks/check.py --details

[Topic guide](../../SHADOWS.md) · [Sources and methods](../../SOURCES.md#study-675)
