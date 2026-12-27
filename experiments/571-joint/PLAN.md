# 571 · Can changing just the probe strength align the roots?

In [568](../568-shared/) the energy
and momentum differences had separate
zeros at a common release. At a=0 the
separation shrank from about .083 to
.072 as b rose from 1/54 to 1/30.
Extrapolating linearly in b² suggests
a zero of that separation near b=.079.
The equations for u and the scaled
detector v/b depend on b through b²,
but linear extrapolation may fail.

Keep the original single probe and the
a=0 pulses, amplitudes .73 and .66,
σ=1. Vary only the common probe amplitude
b besides the common release time q.
Use [566's](../566-invariants/) A,B and

    G(q,b)=(A₊−A₋, B₊−B₋),

where + and − refer to the sign product.
Seek a zero on [14,16] × [1/32,1/8].
There is one q and one b for both
launches. We could read at 16 after
either launch. No hidden timing or
amplitude difference can help a reader.

## Predictions and search

* Predict a reversal of the root order
  and a nonzero boundary winding, with
  a collision around b∈[.06,.10].
  Seek boundary clearance above .0005.
* Measure G along the full boundary
  counterclockwise. Use steps 1/512
  in q and 1/384 in b. First compute
  the full q trace at all 37 grid
  strengths. Round A,B separately to
  10⁻¹⁰ and subtract to define each
  polygon vertex. Use integer crossing
  counts and check distance along the
  segments. Compare the passes at two
  resolutions per solver.
* If the winding is nonzero, find the
  lowest neighboring pair of b values
  with nonzero strip winding. Bisect
  that strength interval ten times by
  generating a new q trace each time.
  Prefer the lower half when both
  have nonzero winding. Only treat
  winding as defined for polygons
  avoiding the origin. Mark a boundary
  hit or an unresolved subdivision.
* On success evaluate one more b, the
  midpoint of the remaining strip.
  Find the closest native q sample
  there, subdivide its adjacent
  intervals at spacing 1/32768 and
  take the closest actual sample among
  these, preferring earlier times.
  Predict distance below 10⁻⁵.
  If there is no winding, still
  report the closest point on the
  initial grid as a control.
* Report results even if the search
  fails. A winding of zero need not
  exclude a collision. A hit in the
  interpolated grid does not prove a
  collision in the continuous wave.

## Analytical checks

Use [566's energy estimates](../566-invariants/README.md#how-much-can-the-curves-bend)
to bound curvature along q for these
amplitudes. Give an explicit sufficient
condition on solver error and bending
along b that would make a nonzero
winding conclusive. Keep unverified
assumptions explicit. Compare nested
subsamples of the boundary.

## Tables

In tests.csv give the grid rows in
ascending b then the extra evaluations
in order. Set stage=0 for the grid,
1 through 10 for bisections and 11
for the final midpoint. Use fields

    stage,code,numA,numB,qA,qB,gap,qmin,dmin

Encode b by code=384·2048 b. Give
coordinate crossing counts and estimated
times on the 512-step polygon, signed
gap q_A−q_B and the closest polygon time
and distance. Prefer the closest pair
of roots with ties by earlier A then B.
Use zero for a missing root time or gap.
Break distance ties by earlier q.
Round times, gap and distance to 10⁻⁸.

In controls.csv give the boundary in
order, starting at (14,1/32), omitting
the repeated final point. Follow with
the closest actual sample described
above. Use fields

    stage,code,tick,Aplus,Bplus,Aminus,Bminus

Use stage=0 for the 2120 boundary nodes,
stage=11 for the final sample or −1
for the fallback. Give tick=32768 q.
Round the four measurements to 10⁻¹⁰.

## Verification

Use 568's spatial and pre-14 time
resolutions and then 512 steps per unit.
Make root and distance estimates before
rounding. Only winding uses the rounded
readings. Require agreement on winding,
root counts and strip choices. Check times
to 10⁻⁴, distance and raw observables to
10⁻⁶ at common nodes. For the final direct
sample check its time, distance and vector
at that time independently. Require
relative energy and charge drift below
10⁻⁵ and edge error below 10⁻⁷ at |x|≥40
throughout the sampled points.
Use NumPy and the two independent solvers
from 566. Replay every row by default,
with optional --details.
