# 498 · Can a ripple hide a turn without a spatial mean?

The [two probes of 497](../497-repair/) made
a five-turn launch read as five again. Its ripple
also went round five times. Change the ripple to
**four cycles**, leaving the count at five. Now
the opposite pair will give the same signal as
one camera. Can it give the same wrong answer?

Keep the full nonlinear evolution of [496](../496-subtract/).
Set R=5/2 and θ=x/R. Use

    u_tt = u_xx − u_t/2 + (1−|u|²)u,
    u(0,x) = exp(i[5θ+δ sin(mθ)]),   u_t(0,x) = −5u(0,x)/4.

First take m=4 and δ=0. Then take m=3,4,5,6,7,
in each case taking δ in millionths of a radian
(ppm) equal to 1,3,10,30,100,300,1000 in order.
These 36 launches meet [457's smoothness limits](../457-nodes/).
With d=|δ| and w=m/R, bounds on the first four
physical derivatives of exp(iδ sin(mθ)) are

    wd, w²(d+d²), w³(d+3d²+d³), w⁴(d+7d²+6d³+d⁴).

Even at w=2.8 and d=.001 each is below .063.

## Which frequencies survive?

At launch, writing eₖ=exp(ikθ),

    u = e₅ + (δ/2)(e₅₊ₘ − e₅₋ₘ) + O(δ²).

Call k=5−m the lower sideband. For small fields the
linearized evolution has rates

    −1/4 ± √(17/16 − (k/R)²).

One rate is positive exactly for |k|≤2. Growth in
the actual wave depends on forcing by the other
components and the initial velocity too.

Rotating by 2π/m multiplies the launch by
exp(10πi/m). Uniqueness and rotation symmetry
preserve this relation, so only k=5 mod m
can occur. The mean vanishes for every m here
except 5. For m=4,6 only **odd** k occur.
The opposite field is then −u at all times.
Removing the mean and differencing opposite
probes both give the original field exactly.
For m=3,7 the leading slow component is even
and the opposite pair deletes it.

### Five readings on the same wave

At θ=jπ/4, j=0,1,2, use the squared magnitude
of each of these complex fields. All spatial
measurements are simultaneous on a shared scale
and phase. Filtering happens only at observation.

| p | Field | What this costs |
| ---: | --- | --- |
| 0 | u | One brightness |
| 1 | u minus spatial mean | Global complex mean and local field |
| 2 | Half the difference from the opposite field | Two sites |
| 3 | u minus modes −2 through 2 | Five complex Fourier coefficients over the ring and local field |
| 4 | Keep k=3 or 5 mod 8 | Six sites |

For the last filter use eight equally spaced
positions offset by hπ/4 from the camera,
h=0,…,7. Weight their fields by cos(3hπ/4)/4.
Two weights vanish. Summing the geometric series
on each frequency gives exactly the stated filter.
It discards all five slow modes and keeps k=5.
This choice favors the count being tested.
It would erase pure k=7, for example.

For the special m=4 case the six-site rule
simplifies further. Only k=1 or 5 mod 8 can occur,
so the same filtered field is

    (u(θ) − exp(−iπ/4)u(θ+π/4))/2.

This two-site formula uses knowledge of the
spatial symmetry. Neither construction guarantees
that the surviving components evolve undisturbed.

## Numerical checks

Use the two [rules and comparison safeguards of 496](../496-subtract/PLAN.md#decision-checks),
including quadratic extrema, completed gate
traversals and the time 19 cutoff. L skips
launch, counts peaks above exp(−5π/2) until the
first at or below that marker, then halves the
tally and rounds up. E waits for .004 then counts
each rise to .007 and back to .004. When the
jth such peak is strictly below exp(−πR/2−πR/(4j))
it gives j−1. A missing decision through 19 is
separate from a wrong count.

Use both independent NumPy solvers of 496 adapted
to the **whole** ring. Use complex double precision,
the full spatial grid, and pointwise nonlinearities.
Double the spatial resolution and then also the
time resolution, giving three meshes per route.
Include one sample beyond 19.

| Route | Spatial points | Steps per unit | Method |
| --- | ---: | ---: | --- |
| A | 64 | 256 | Fourier second derivative with classical RK4 |
| B | 80 | 288 | Fourth order composition of cubic kicks and exact linear flow after removing damping |

For B use hyperbolic functions for all |k|≤2.
Compute p=3 by FFT coefficients in A, direct
spatial sums in B. For p=4 use the explicit six
weights in A and the eight-point transform in B.

For every mesh check that the lower sideband
coefficient at launch differs from −δ/2 by at
most δ²/2+10⁻¹⁴. At each site through time 19
check the following absolute field errors against
.00001. For m≠5 check the mean against zero, for
even m check the opposite field against −u and
for m=4 check p=4 against the two-site identity.

Use tests.csv for A and controls.csv for B.
Give 1,080 rows each in launch, j, p, rule L,E
order with the following columns.

    m,ppm,j,p,rule,k,call,ext,peak,pt,gap,swing,
    mean16,side16,space,time,height,shift

Columns follow [496](../496-subtract/PLAN.md#decision-checks)
with n fixed to five, s omitted and diff replaced
by side16, the magnitude of the lower sideband at
time 16. Keep the same resolution criteria including
the absolute .00001 agreement across routes on
mean16 and side16. Use −1 if no call and also
for missing stopping height and time. Write at
least nine significant figures for nonzero real
data. Flag disagreements as open. Report totals,
including misses. These safeguards cannot rule
out numerical errors shared by all six meshes.

## Predictions before calculation

1. All symmetry and launch checks pass. On the
   pure launch every reading gives five. With
   m=5 and ppm=3 at θ=0, L gives four raw and
   five after each subtraction.
2. For **m=4 and m=6 separately** at θ=0, for
   at least one positive amplitude through
   30 ppm, predict L gives four on p=0,1,2 and
   five on p=3,4. Predict the magnitude of
   mode 5−m at 16 exceeds 100 times δ in those
   cases. Take the smallest such amplitude in
   m=4 as the candidate for a later proof.
3. With m=3 or 7 predict at least one resolved
   L failure (wrong or no stop) on p=0 restored
   to five by p=2. For every m≠5 expect p=0 and
   p=1 to give equal answers on resolved pairs.
4. Among all 108 observations per filter predict
   at least 95 correct L answers **each** for
   p=3 and p=4. Expect E to give more correct
   answers than L on the original reading when
   both resolve. Count regressions for each
   filter, retaining failures even if rare.

The sites and amplitudes are a selected grid,
with repetitions by symmetry. A success rate
here has no population interpretation.

`sidebands.py` writes A then invokes
`check.py --write` for B. By default the checker
recomputes B and compares both tables. Require
exact discrete B entries and absolute differences
through .000001 on continuous entries, .0001 for
times and shifts. Use `--details` for breakdowns.
