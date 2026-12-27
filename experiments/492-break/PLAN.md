# 492 · Can a ripple fool the single brightness marker?

The [one-marker proof](../489-order/#one-fixed-brightness-level)
assumes an evenly wound launch. Look for a
failure with **small counts** and smooth errors
in the starting angle. Evolve the nonlinear wave
itself. This is a numerical search. Even agreement
between all grids will leave the continuum claim
open.

## What would count as a failure?

Use physical distance x on a ring of radius R=5/2,
θ=x/R, and the [usual model](../457-nodes/PLAN.md)

    u_tt = u_xx − u_t/2 + (1−|u|²)u,
    u(0,x)=exp(i[nθ+δ sin(lθ)]),   u_t(0,x)=−5u(0,x)/4.

At one point watch raw brightness B=|u|².
Skip the launch. Count the local maxima strictly
above M=exp(−πR), **stopping at the first
maximum at or below M**. For L preceding maxima
return ⌈L/2⌉. No timestamps or intervening zeros
enter the rule.

* Count a wrong answer only if the rule stops.
* Keep no stop through t=19 separate. A later
  peak could still trigger a decision.
* Also check two possible warning signs. Is
  the first minimum visibly positive? Do two
  consecutive high peaks share one excursion
  above M? Count each extra peak on the same
  excursion as one join, excluding launch.
  A small minimum does not establish an exact
  zero. A join can occur even for a correct call.

## Where a small perturbation might matter

Choose n=5,6,7,8,10,12. For each n use all
17 cases of this menu, expanding every ± in
positive, negative order.

| l | δ in millionths of one radian | 12 sites, j=0,…,11 |
| ---: | --- | --- |
| 0 | 0 | θ=2πj/12 |
| 1 | ±600000 | θ=2πj/12 |
| 3 | ±100000 | θ=2πj/12 |
| n | ±100, ±30, ±10, ±3, ±1, ±.1 | nθ=2πj/12 |

These are [457's permitted smooth ripples](../457-nodes/).
Apply [471's four derivative bounds](../471-early/PLAN.md#two-sites-at-opposite-ends)
to p=exp(iδ sin(lθ)). In physical distance,
the four magnitudes are all below .241, .236,
.054 in the last three rows respectively. In
particular, at l=n put v=l/R≤4.8 and D=v|δ|≤.00048.
For order four the two components after removing
p are bounded by D⁴+4v²D² and v³D+6vD³.
The ripple can have many wiggles because its
amplitude is so small.

For l=n the field repeats exactly every 2πR/n.
Use one repeating cell, retaining both signs and
the zero mode. In the initial field

    exp(i nθ) + (δ/2)(exp(2i nθ)−1) + O(δ²)

even a tiny δ seeds the **spatial mean**.
When the wave is small, the linearized mean
obeys a″+a′/2−a=0. One solution grows as
exp[(√17−1)t/4]. The other growing spatial
frequencies on the full ring are m=±1,±2
since |m|/R<1. Measure

    low(t) = √Σ_{|m|≤2} |û_m(t)|²

using Fourier coefficients normalized by the
number of grid points. This keeps just the mean
for l=n. A low mode might lift the valleys and
lower alternating peaks at a real-valued site.
The cubic force couples the modes, so this
argument alone cannot tell us which peak wins.
Reflection followed by conjugation fixes the
launch about zero. The field at j=0 stays real.
For l=n this also holds at j=6.

## Two independent computations

Use complex double precision with NumPy.
Evaluate products on the spatial grid. Test
the effect of both Fourier truncation and
aliasing by doubling that grid. In each route
run three meshes, first coarse, then twice as
many spatial points, then also twice as many
time steps per unit.

| Route | Full ring at first | Repeating cell at first | Steps per unit at first |
| --- | ---: | ---: | ---: |
| A | 96 | 24 | 256 |
| B | 120 | 36 | 320 |

Route A uses the Fourier second derivative and
classical fourth-order Runge–Kutta directly
on u and u_t. Route B first changes variables
to Y=exp(t/4)u. Now Y_t(0)=−Y(0) and

    Y_tt = Y_xx + (17/16−exp(−t/2)|Y|²)Y.

For a step s add s/2 times the last force
to Y_t, propagate the unforced wave exactly
on its Fourier grid for s, advance time by s,
then repeat the half kick at the new time.
Compose these symmetric steps with lengths
a h, (1−2a)h, a h where a=1/(2−∛2). This
cancels the cubic error. The backward substep
also moves the time used by the force backward.

At each site use local extrema on the time
mesh. Refine time and height at each with the
quadratic through the three neighboring values.
Clamp negative interpolated minima to zero.
Include one sample beyond 19 and keep refined
times at most 19. For each decision prefix keep
alternating minima and maxima, starting with
a minimum, ending at the stopping peak or last
observed peak. Discard an incomplete final swing.

## Tables and numerical safeguards

Give 1,224 rows each in `tests.csv` (A) and
`controls.csv` (B) in count, menu, site order.
Use physical units and at least nine significant
digits for nonzero continuous values.

    n,l,ppm,j,high,call,joined,first,last,tstop,stop,gap,swing,
    low0,low12,low16,space,time,peaks,times

The first four fields specify the case, with
ppm the signed millionths. Give the finest
grid's L, answer, joins, first minimum, last
high peak height, stopping time and stopping
height. Use −1 for missing data, including
an answer if there was no stop. Give the
smallest distance from M over peaks and valleys
used for joins, then the smallest absolute
change between successive extrema starting
from launch. Give low(t) at times 0,12,16.

The last four columns give absolute refinement
errors. First take the largest brightness
disagreement through t=19 at common sample times
from doubling space and from doubling time.
Then compare all refined extrema through the
decision across the three meshes within each
route. Give maximum height and time differences
from the finest mesh. Use −1 for these two if
the decision prefix lengths, stops or join
locations differ.

For a **resolved numerical outcome** require
in both routes

* matching prefixes within the route, space
  and time errors ≤.00002, peak and valley
  height errors ≤.00001, time shifts ≤.005,
* matching high, call and joined across routes,
  with first, last, stop, gap, swing and low
  agreeing within .00001, tstop within .005,
* gap and swing above ten times the largest of
  10⁻⁸, the two routes' extrema height errors,
  and discrepancies between routes on first,
  last and stop.

Keep everything else open. Call a first minimum
visibly positive only when both estimates also
exceed that same tenfold guard. Evaluate
predictions using resolved rows alone. These
tests cannot exclude a feature missed on every
mesh. The reported errors are differences
between computations. They give no rigorous
bound for the PDE.

## Predictions before running

1. All 72 pure cases resolve and give n.
2. At least one l=n case at j=0 or 6 stops
   with an answer **below n**.
3. With l=n and |ppm|=100 at least one case
   has no stop through 19 and at least one
   has a join. For every such launch low(12)
   exceeds 100 times low(0) and low(16)>.01.
4. At least one l=1 or 3 case has a visibly
   positive first minimum.
5. At each n at least one l=n, |ppm|=.1 case
   stops correctly.

As a numerical control, flipping the ripple sign
must reproduce the other brightness trace after
shifting j by 6 for l=1 or n and by 2 for l=3.
This follows by rotation and a constant phase.
Check maximum disagreement ≤.00001 over all
sampled times in each route. These symmetry
partners do not give independent replications.

`break.py` writes A and invokes `check.py --write`
for B. The checker uses no driver code. By default
it recomputes B and compares both saved tables
without writing either. Allow 10⁻⁶ absolute
variation on replay of continuous B fields and
.0001 on times of extrema and their shifts,
preserving discrete fields. Report resolved,
open, no stop, wrong and every missed forecast.
Use `--details` for a breakdown and examples.
