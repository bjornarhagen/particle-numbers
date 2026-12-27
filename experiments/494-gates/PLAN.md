# 494 · How many calibrated levels let us stop?

[489](../489-order/#one-fixed-brightness-level)
uses one brightness marker and exact continuous
observation. [491](../491-tolerance/) tested a
misplaced marker. Here every calibrated level
is exact. Instead add continuous measurement error
**before** the detector changes the scale.

## The information allowed

Keep [487's pure launch](../487-small/) with n≥5.
At displayed time t the report is

    D(Iₙ(τ(t))+e(t)),       |e(t)|≤ηₙ.

Here Iₙ is raw brightness. The clock τ is any
continuous strictly increasing bijection of [0,∞)
onto itself. The response D is any continuous
strictly increasing bijection of [0,1] onto itself.
Use only errors leaving its input in [0,1].
Each calibrated level is an interior point fixed
by D. The levels are chosen before observation.
The clock and detector are fixed throughout one
trace and can differ between possible explanations.
Even allow a known exact launch reading and a known
zero limit as t tends to infinity.

A reader may observe the whole continuous trace.
It must give the right answer on each permitted
record after some finite displayed time. No common
time bound is required. Predict

* **two** fixed interior levels never suffice with
  any positive absolute allowances ηₙ, even knowing
  the count is one of two particular adjacent large
  integers,
* two suitable levels do suffice to determine the
  count from the entire **infinite** record when
  the errors are sufficiently small,
* **three** suitable levels suffice to stop in
  finite time, with the same leading accuracy
  requirement as 491's misplaced marker.

The last two are existence statements at specified
accuracies. The first applies to arbitrary positive
fixed allowances at the two possible counts. It
also applies to adaptive observation of the same
record, since we give access to every moment up to
the decision. We do not allow changing the calibrated
levels, changing the noise tolerance or commanding
the clock during the run.

## Why two cannot certify the end

Take any 0<a<b<1 and m=n+1 with n≥10⁶.
Let J be the number of n's postlaunch peaks strictly
above b. It is finite. For J=0 use launch in place
of its last such peak. By [489's ordering](../489-order/PLAN.md#larger-counts-have-brighter-returns)
the corresponding m peaks are also above b.
The counts could be given to the reader as the pair
{n,m} before the two levels are chosen.

### One real record at n

Use identity response and time. Report n exactly
through the descent from peak J to level a.
After that instant let u denote elapsed displayed
time. The true brightness is always between zero
and b since all remaining peaks are at most b.
Fix

    0<d<min(a,b−a,ηₙ).

Clip the brightness from below at d/(1+u)
and from above at b−d. This one continuous
report satisfies the error bound indefinitely,
starts at one and tends to zero.

### Reproduce any finite prefix at m

For any finite H>0 reproduce the record through
u=H. Fix 0<w<min(a,b−a,ηₘ/2). Construct G, the
inverse of m's detector, by increasing linear
interpolation. It fixes 0,a,b,1. Also specify

    G(d/(1+H))=a−w,       G(b−d)=a+w.

Map n's first J postlaunch peak heights to
m's corresponding heights. They all lie above b.
Until u=0 the true wave of m can reproduce
the report exactly with no error. Match the
increasing and decreasing branches by inversion
as in [489](../489-order/PLAN.md#match-the-entire-record).
At u=0 the physical brightness of m is a.

Next let m's clock run sufficiently slowly that
its true brightness stays within w of a through
u=H. This uses a strictly positive rate over a
finite interval, possible by continuity. G of
every report on this part also lies within w
of a. Choose the pre-response error to give that
value exactly. The error starts at zero and costs
at most 2w. After H continue the clock at rate
one, and taper the error continuously to zero.
For example interpolate from the last noisy input
to the current true input by a weight that drops
from one to zero on a sufficiently short interval.
Strict slack in 2w<ηₘ makes this possible. This
also keeps the noisy input in [0,1] and the
limiting reading zero.

The reader must decide in finite time on the one
real n record. Choose H reaching past that time.
The m record has the same prefix, so the reader
gives the same answer. The m explanation may
depend on H. This proves a finite-stop obstruction
even if there is no uniform deadline. It does
not produce one m explanation of the entire
infinite n record. The reader is given no separate
indication of the true zeros during the run.

## How three levels solve the timing problem

Use [491's marker and margins](../491-tolerance/).
Set T=πR, R=5/2, X=exp(−T), A=T/2, and let
the allowed physical error depend on the true n,

    ηₙ=Cₙ X/n,    Cₙ=.05 for 5≤n<256,
                  Cₙ=A−6/n for n≥256.

A common smaller allowance, for example .05X/N
with a supplied ceiling N≥n, also works. The rule
itself needs no n or N. Calibrate the levels

    a=X/32,      g=X/16,      b=X.

Use the following rule in the displayed trace.

1. Wait for a. Then wait for g and back to a,
   taking the first hits. This completes a return.
2. If the report ever exceeded b between those
   last two hits, count the return and repeat
   from the wait for g. Otherwise stop.
3. Give the ceiling of half the counted returns.

The check level g ensures the reader can recognize
a complete return **even when it never reaches b**.

Indeed ηₙ<X/64. The first 2n+1 true peaks all
exceed .09X. With h as in 491,
t₂ₙ₊₁≤(2n+1)πh and Y²>1 there, so

    H₂ₙ₊₁/X ≥ exp[−(2T·17h²/32+πh)/2] > .09

by h<.584. Therefore every one of those peaks
exceeds g+ηₙ, and every intervening true zero
has report below a. No extra a-to-g-to-a cycle
is possible on a monotone half of a swing. The
separation g−a>2ηₙ prevents the reverse crossing.
Thus the measured segment of each return includes
its true peak instant. The [bounds in 491](../491-tolerance/PLAN.md#model-and-predictions)
give H₂ₙ₋₁>X+ηₙ and H₂ₙ₊₁<X−ηₙ. So the rule
counts either 2n−1 or 2n peaks and stops in finite
displayed time, even if an intermediate report
touches b exactly.

### With an infinite record

Using only a and b, take the total number of rises
strictly above b separated by visits to a, starting
after the first a. More formally take the largest
number of times with reports above b preceded and
separated by reports at or below a. The same proof
applies since b−a>2ηₙ, and all true heights after
return 2n+1 are still smaller. This recovers n by
the same rounding. Knowing the total number requires
deciding that no later rise will occur. The prefix
argument shows that in general this decision cannot
be made at any finite stop on every real trace.

## How much noise defeats these three levels?

For these particular three levels, even the entire
trace can fail with an allowance AX/N, using the
same ceiling N=n+1 for both counts n,n+1 at n≥10⁶.
Together with the positive result this gives a sharp
leading constant as n grows. Other triples may have
different thresholds.

Let m=n+1. Start with the exact peak interpolation
φ in [489](../489-order/PLAN.md#how-far-the-exact-clock-must-bend),
mapping n to m. Here h is the inverse frequency of
n as in 491, and r is the ratio of inverse frequencies
at m and n. At z=a,g,

    0 < φ(z)−z ≤ z[(1+47h²)exp(12·1.00001/n)−1] < X/N.

Use −log z≤T+5 log 2<12 and 1−r<1.00001/n.
For the last inequality use z≤X/16, nh<2.50001
and exp(x)≤1/(1−x) for 0<x<1.

Add one knot to the interpolation as in 491,
sending

    Zₙ=X(1−A/(2n))   to   Zₘ=X(1+A/m).

It lies strictly between the two corresponding
peak pairs with indices 2n and 2n+1. Since the
latter peaks exceed .09X in both records, a,g
are below the changed segment. Write Φ for the
new map and choose the clock of m by matching
each monotone branch, so Iₘ(τ(t))=Φ(Iₙ(t)).

Implement the following two raw perturbations
by increasing piecewise linear maps fixing zero
and one. Each list gives the three inputs to
send to a,g,b in order.

    Wₙ uses a, g, Zₙ.
    Wₘ uses Φ(a), Φ(g), Zₘ.

Moving the inputs this way costs at most AX/N
at each knot and therefore everywhere. Applying
W to a true brightness is just adding a permitted
continuous error, vanishing at launch and in the
limit. Use identity response at n. At m the detector

    D = Wₙ ∘ Φ⁻¹ ∘ Wₘ⁻¹

fixes all three levels exactly and gives identical
reports at every displayed time. This construction
allows different detectors. All bounds concern
raw input error before those responses.

## Checks before scoring

### Two levels and a finite observation

Use n=10⁶,1000003,1346269,10¹² in order,
each followed by H=1,10³,10⁹. Take m=n+1
and the common bound η=X/m. In the prefix
construction use levels a=X/32,b=X and
d=w=η/4. We have J=2n−1 by (2) of 491.
Use m's physical clock rate w/(mH) after the
matched prefix through elapsed displayed time
H. The physical brightness derivative has
magnitude below .81m by 489, so the two
errors together stay below 1.81w<η.

Save 12 rows to `tests.csv`

    n,H,J,bend,stretch,bits

At the report X/2 give bend=m[G(X/2)−a]/X,
rounded down in units of 10⁻¹². Predict it in
(.1209,.1211). Give stretch, the floor of the
inverse detector's first slope through d/(1+H).
Predict it above .12m(1+H). Give bits as the
least nonnegative integer with 2^(−bits) at most
the displayed-to-physical clock rate w/(mH).
This describes the slowing used in this witness,
not a precision requirement on the reader.
Predict 54 at the first row and 123 at the last.

### Three levels

Use n=5,6,7,8,34,255,256,610,10⁶,1000003,
1346269,10¹² in order, giving 12 rows to
`controls.csv`

    n,split,reach,margin,a_shift,g_shift

Give the following sufficient margins rounded
down in units of 10⁻¹².

* split = 1/32−2Cₙ/n
* reach = exp[T−(2n+1)πh/2]−1/16−Cₙ/n
* margin = .5−Cₙ for n<256, otherwise
  (6−4.31−376/n)/n.

Predict all positive even before rounding.
Predict split below .001 at n=256, reach
in (.03,.05) at five and above .90 for n≥256.

At n≥10⁶ also give, for z=a,g in order,

    (n+1) z [(1+47h²)exp(12·1.00001/n)−1]/X,

rounded up in the same units. Predict these
upper bounds on scaled displacement in (.37,.38)
and (.74,.76) respectively. At smaller n use
−1 in both columns.

Use two independent standard Python calculations.
Driver uses Machin's formula, integer roots,
direct exponentials and the interpolation as
written. Checker uses arctangents of 1/2 and
1/3, bisection for roots, reciprocal exponential,
rationalized kh−1 and scaled knot coordinates.
Check scalar bounds including 491's peak signs
at J, every comparison and all rounding with
rational enclosures. Preserve misses and leave
inadequate precision or disagreement open.
Verify both tables by default with extra
reporting under `--details`.
