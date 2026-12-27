# 496 · Does the growing mean explain the missed counts?

In [492](../492-break/) a five-turn launch
gave **four** at a single camera. The ripple
was only three millionths of a radian. An
initially tiny spatial mean of the complex
field can grow while the main wave fades.
It can add to the signal on one return and
subtract from the next. Does removing this
mean at the detector help? Can two sites
achieve the same effect?

This is a numerical follow-up **after seeing**
492, including the same five-turn case selected
in [493](../493-witness/). It keeps the full
nonlinear evolution, including its zero mode.
No measured signal is fed back into the wave.

## Three ways to read the same wave

Use R=5/2, θ=x/R, z=nθ and

    u_tt = u_xx − u_t/2 + (1−|u|²)u,
    u(0,x)=exp(i[z+δ sin z]),     u_t(0,x)=−5u(0,x)/4.

The spatial field repeats every 2π in z.
At each site compare these brightness signals.

| p | Measured quantity | Extra information |
| ---: | --- | --- |
| 0 | ‖u‖² | None |
| 1 | ‖u−mean(u)‖² | Complex spatial mean |
| 2 | ‖(u−u′)/2‖² | Complex field u′ at one other site |

The bars denote complex magnitude. Use simultaneous
measurements with a common phase and scale for the
last two signals. Subtraction takes place **before
squaring**. The mean is over the full ring, equal
to the mean over any one repeating cell.

### Locate the second site without knowing n

At launch compare u to the field u′ successively
1/2, 1/4, 1/8, … of the whole ring away. Take
the first site with |u−u′|>1. This requires
multiple launch probes, or repeatable launches
and a movable probe. Thereafter the two probes
alone suffice, recording simultaneously.

Indeed write n=2^v m for odd m. Until trial
s=v+1 the displacement is a whole number of cells.
At that trial it is a half-cell modulo a cell.
The field separation is 2|cos(δ sin z)|>1 on
this menu. This takes v+1 comparisons and reveals
v. Check the trial sequence directly at launch.
For subsequent observations use that half-cell
shift. If u=Σaᵣ exp(irz), this difference divided
by two keeps exactly the **odd** modes r, since
the shift multiplies each mode by (−1)ʳ.
Thus it removes the mean along with all other
even modes. The leading even modes at launch
are visible in

    u=exp(iz)+(δ/2)(exp(2iz)−1)+O(δ²).

This reasoning depends on pure launches or
this ripple with precisely n periods. It gives
no guarantee for a general smooth disturbance.

## Two decisions per signal

Use the same calibrated nonlinear equation
for all three measurements. Neither decision
uses observed time values.

* Late rule L as in [492](../492-break/).
  Skip launch and count each local maximum
  strictly above exp(−πR) until the first one
  at or below that mark. Halve the tally and
  round up.
* Earlier rule E as in [487's adjustment](../487-small/#post-plan-deduction-about-the-high-gate).
  Wait for .004, then repeatedly for .007
  and back to .004. At the jth completed
  return compare the maximum on the last
  .007 to .004 segment against

      exp(−πR/2−πR/(4j)).

  If it is strictly smaller, stop and give j−1.

Count calls only for decisions completed by
time 19. Keep **no stop** separate. Future
observations may yet reveal a stopping peak.

## Inputs and independent meshes

In order, take n=5,6,7,8,10,12. Within each
count take δ in **millionths of a radian**

    ppm = 0, ±.1, ±1, ±3, ±10, ±30, ±100

using plus before minus. At each launch observe
z=2πj/12 with j=0,3,6,9 in order. These are
312 traces, a selected subset of 492. The
quarter-cell sites in this simulation can be
specified using n. The trial procedure for the
paired readout works from any starting site.
The j=0 site is the same for every n.

Use independent NumPy calculations in complex
double precision. Sample one cell uniformly in
z, retaining **all** discrete spatial frequencies,
using pointwise products on the spatial grid.
Use three meshes in each route, first as below,
then double space resolution, then also double
time resolution.

| Route | Cell points | Steps per unit |
| --- | ---: | ---: |
| A | 16 | 256 |
| B | 20 | 288 |

A uses a Fourier second derivative and classical
fourth-order Runge–Kutta on (u,u_t).

B sets Y=exp(t/4)u with Y_t(0)=−Y(0). Alternate
the exact Fourier evolution of

    Y_tt=Y_xx+(17/16)Y

with velocity kicks from −exp(−t/2)|Y|²Y.
Include the hyperbolic zero mode of this linear
evolution. Compose symmetric half kick, full
linear step, half kick with step lengths ah,
(1−2a)h, ah for h the time step and
a=1/(2−∛2). Advance the time argument for the
kicks with the linear steps, including the
backward step.

Compute all signals from the same field samples
in each run, without changing the evolving state.
Include one sample beyond time 19. Require the
following in each run.


* Sign partners δ and −δ agree in all three
  signals after shifting j by six modulo 12,
  within .00001 over all times through 19.
  Rotation by half a cell and a sign change
  give this symmetry. These are repeated tests.
* At launch the complex spatial mean agrees with
  −δ/2 to within δ²/2+10⁻¹⁴. For every nonzero
  δ its magnitude at 16 should be at least
  100 times its initial value. This last check
  is a forecast against inadvertently deleting
  the mean during evolution.

## Decision checks

Locate extrema in the time samples. Refine
each by the quadratic through three successive
samples, clamping negative minima to zero. Retain
extrema through 19. Use the sequence of extrema
as vertices, starting at launch and ending at
the true mesh sample at 19. Read L from peaks
and E from traversals between vertices. For E
include a return completed by the final endpoint.
A stop for E requires reaching .004 after the
peak. Its reported peak time is only diagnostic.

Compare the vertices through the decision in
each mesh. For L stop at the deciding maximum.
For E include the next minimum completing
the decision or the endpoint if needed. With
no stop keep every extremum. Include the endpoint
also in that case for E. In both rules omit
the endpoint from swing sizes and the number
of extrema.

For each route give 1,872 rows in count, ppm,
site, p=0,1,2 and then rule L,E order.
Use `tests.csv` for A and `controls.csv` for B.
Use physical units and at least nine significant
digits on nonzero continuous values.

    n,ppm,j,p,rule,s,k,call,ext,peak,pt,gap,swing,
    mean16,diff,space,time,height,shift

On the finest mesh give the following.

* Trial number s for locating the partner. For
  k give preceding high peaks for L or completed
  returns through decision for E. Give the call
  (−1 for no stop), number of extrema in the
  comparison, height and time of the stopping
  peak (both −1 without a stop).
* For gap use the smallest absolute margin on
  the tested peaks against their thresholds.
  For E include distances of all vertices used
  to both gates too. For swing take the smallest
  absolute brightness change between consecutive
  extrema, starting from launch.
* Give magnitude of the complex mean at 16, and
  the largest absolute brightness difference
  between p=1 and p=2 through 19 on that site.

Give maximum absolute brightness differences
at common sample times through 19 upon doubling
space, then doubling time, for this p. Give
the largest height and time discrepancies over
the compared vertices between either coarser
mesh and the finest. Use −1 for both if k,
call, vertex types or lengths disagree.

Resolve a numerical outcome only if

* both routes have matching meshes as above,
  space and time differences ≤.00002, vertex
  height difference ≤.00001, shift ≤.005,
* across routes s,k,call,ext agree, peak, gap,
  swing, mean16, diff agree within .00001,
  and pt within .005,
* gap and swing in both routes exceed ten times
  the largest of 10⁻⁸, both vertex height errors
  and the disagreement across routes on peak.

Keep all other rows open. This guards comparisons
on the sampled grids. It cannot exclude a feature
missed on every grid or bound the PDE error.
Measure repairs and regressions only on pairs
where both outcomes resolve. Classify each as
correct, wrong or no stop, and keep all transitions.

## Predictions before the new calculations

1. All pure cases resolve correctly for both
   rules and all signals. All trial numbers,
   sign pairs and mean growth pass their checks.
2. For n=5, ppm=3 and j=0 predict L gives
   four on p=0 as before, and five on p=1,2.
   E gives five throughout this example.
3. Among the 312 raw traces, L has both wrong
   answers and traces without a stop. E gives
   more correct calls than L on resolved pairs.
   Risk the prediction of at least one E trace
   without a stop at five turns and |ppm|=100.
4. For each of p=1,2 predict at least 50 L
   repairs from a raw wrong count or no stop
   to correct, at least 300 correct calls for
   each rule, and **zero regressions** from a
   correct raw call to wrong or no stop.
5. Predict equal decisions for p=1 and p=2 on
   all resolved pairs. Also predict diff below
   .001 for every resolved trace. This tests
   how much it mattered that the pair deletes
   more than the mean.

Keep any misses and counts of open rows.
These are comparisons on a chosen grid without
probability or generalization claims.

`subtract.py` generates A and calls the independent
`check.py --write` for B. By default the checker
recomputes B, checks both tables and the forecasts
without rewriting. On replay require exact discrete
fields and allow absolute changes through .000001
on continuous B fields, .0001 on times and shifts.
Use `--details` for breakdowns and transitions.
Neither program uses scripts or data from 492.
