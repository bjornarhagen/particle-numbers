# 462 · How many sites need a direction reading?

Experiment [459](../459-spectrum/) recovered
the starting count from one picture using
a full grid. Can we keep a few shifted
groups of five? We predict **five more
readings for each sixfold increase in the
range**, even when the brightest Fourier
peak sits one place off center.

## Assumptions

Keep the nonlinear wave, inward push,
radius 5/2 and observation time
T=(5/2)π(3−√5)/2 from 459. Keep
its arbitrary unknown phase φ, unknown
single sine ripple of height 0≤δ≤1/4
and unknown orientation ψ. Take
32,768≤B≤n≤N with B and N known.
Use one frame of complex readings
y=exp(T/4)u, with a shared phase and
known direction around the ring. All
processing and timing are exact.

Allow simultaneous errors up to

    .005 max(δ,1/N)   in complex length per reading,
    .0008/N radians   in each angular position.

Here length of the error means the
distance between the true and reported
arrows in the plane. Errors may depend
on all the readings. We do not need
to know δ to use the method.

## The five positions

Let W=N−B+1. Choose the least L≥0
such that 5·6ᴸ≥W. For each shift

    γ₀=0,         γₗ=2π/(5·6ˡ) for l=1,…,L

take readings at nominal angles
γₗ+2πb/5 for b=0,…,4. Compute Fourier
averages Fₗ(h) using weights
exp(−2πihb/5)/5. Use **b only** in
the weights, so the shift remains
in the result. All indices h wrap
around modulo five.

At shift zero use the [peak rule of
459](../459-spectrum/PLAN.md#what-we-measure)
to get a=n modulo five. Remember the
winning bin h. Put p equal to the
representative of h−a in {−1,0,1}.
Keep that bin **fixed** at all shifts.

To see why this works, use the five
coefficients in [459's proof](../459-spectrum/PLAN.md#why-the-peak-rule-works)
including the **exact** pure correction.
Include the common phase in them.
Let P₀ be the largest ideal length,
H=max(δ,1/n). The pointwise error
of this approximation is at most
.061δ. Moving a site through an angle
of .0008/N changes the five-term sum
by at most

    5(N+2)P₀ · .0008/N < .0041P₀.

Apply the pointwise error at the actual
site. The combined error in any average
is at most

    E=.061δ+.005H+.0041P₀.

* If P₀≤H, then E≤.061δ+.01H.
  Thus the entire peak argument in 459
  applies, including the strict partner
  test for either neighboring winner.
* If P₀>H, the ideal center wins,
  since the two neighbors have length
  at most H/2 and all others at most
  H/32. Now E<.071P₀. The measured
  center still wins, and no bin two
  places away can reach half its length.

The five harmonics have distinct
remainders modulo five. Thus for every
shift, with A the ideal coefficient in
the selected bin,

    |Fₗ(h) − A exp(i(n+p)γₗ)| ≤ E.

The unknown angles φ and ψ enter
the same A at every shift. A common
change of angular origin also only
changes the launch angles φ and ψ.

## Six choices per shift

We claim **E<.24 |A|**. This holds
already if P₀>H. Otherwise use the
estimates in 459 with r=nπ(3−√5)/2.

* If a neighbor wins, δ>.298H,
  E<.095δ and |sin r|>.98. The
  winning ideal coefficient is at
  least (.98·.92−.18·.4)δ/2>.414δ.
* If the center wins and δ≤1/n,
  its ideal length exceeds
  (.984·.345−.042)H>.297H.
* For a center win with δ>1/n,
  if |cos r|≥.45δ, the same estimate
  gives a length above .40H. Otherwise
  a neighbor has ideal length at least
  .99·.92δ/2. A center win then requires
  |A|≥.99·.92δ/2−2E>.313H.

Each measured coefficient is within
arcsin(.24) of its ideal direction,
by tangency to the error disk. The
angle of Fₗ(h) times the conjugate of
F₀(h) differs from (n+p)γₗ by less
than 2 arcsin(.24)<π/6, measured
around the circle. This uses
sin(π/12)=(√6−√2)/4>.24.

Start with m=5 and a in [0,m).
At each shift l≥1 the six possible
remainders modulo 6m are a+dm for
d=0,…,5. Choose d for which

    (a+dm+p)γₗ   modulo 2π

is nearest to the measured angle.
The spacing is π/3. Thus we choose
the correct lift uniquely, even across
the full-turn boundary. Replace a by
a+dm and m by 6m. Finally take
B+((a−B) mod m). This gives n.

The procedure uses 5(1+L) sites chosen
in advance. Each extra group needs only
one five-term average and six candidate
comparisons. The smallest shifts can
be very small. This counts measurements
and arithmetic operations, with no
bound on the cost of exact arithmetic.

## What could fail?

**Seven in place of six.** In a model
allowing independent coefficient errors
of .24 times the ideal length, a single
lift with seven choices can be ambiguous.
Two candidate ideal directions at the
second group differ by 2π/7 relative
to their respective first groups.
Choose the initial phases π/7 apart
in reverse order. Now each pair of
ideal directions is π/7 apart. Unit
reports halfway in angle fit both,
since 2 sin(π/28)<.24. This only limits
that two-group comparison under the
relaxed error model. The full wave need
not realize these independent errors.
Changing the disk radius changes the
boundary. This seven comes from angular
spacing and has no established link to
the earlier results on memory length.

**Inaccurate positions.** Set B=Fⱼ,
N=2B and δ=0. If position errors of
2π/N are allowed, an adversary can snap
every nominal site to the nearest point
of the B-site grid. At counts B and 2B
choose phases so both sets of arrows
point right. By [459's grid control](../459-spectrum/PLAN.md#how-can-it-fail)
the lengths differ from one by at most
78/B²<.005/N for B≥32,768. Even an
adaptive reader can receive unit reports
at every step. Thus the scale 1/N in
position matters. This uses independent
site errors rather than a shared rotation.

**Too few sites.** Fix δ=1/8. The scaled
field has length at most 9/8. Round each
coordinate of each answer to the nearest
multiple of 1/1,600. The total error fits
the budget, even with exact positions.
Each report now has at most M=3,601²
possibilities. A deterministic algorithm
using at most s readings, even adaptively,
has at most Mˢ leaves. Exact count recovery
requires Mˢ≥W. Thus logarithmic growth
in W is necessary for the stated family.
This argument does not give that growth
for zero ripple alone or for a yes/no
label such as Fibonacci membership.

## Finite tests

Test the lifting step separately from
the initial five-bin proof. These are
synthetic coefficient comparisons,
not simulations of actual field errors.
Use B=32,768 and the following nested
loops in order.

* m=1,…,12 and w=−1,0,1 set W=5·6ᵐ+w.
* a=0,…,4 selects one offset from
  0, 1, floor(W/2), W−2, W−1. Add it
  to B to obtain n.
* p=−1,0,1 chooses the winning frequency
  n+p. Use t=−1,1 in order for stress
  in either direction.

Take the ideal coefficient A of unit
length at 37°. Rotate the baseline report
by −13t degrees and every shifted report
by 13t degrees from ideal. Both errors
fit the .24 disk since 13π/180<.24.
The comparison angle errs by 26t degrees.
Start with n mod 5 and the winning bin
mod 5. Test every radix-six lift. Record
its digits d₁,…,dᴸ as the integer
sum of dₗ·10^(l−1).

In `tests.csv` write 1,080 rows

    m,w,a,p,t,n,sites,code,recovered,blind,seven

Give the number of sites, digit code
and recovered count. Predict recovery
in every case. At the first lift also
report signed errors in **digits** for
two controls, taking the shortest signed
representative around the circle.

* blind omits p in the candidate angle.
  Predict error t if p=t and zero
  otherwise, giving 360 wrong first
  digits. Omitting p adds 12p degrees.
* seven keeps p but uses γ₁=2π/35
  and seven choices. Predict error t
  on all 1,080 cases since 26>180/7.

For j=24,36,…,156 take B=Fⱼ, N=2B
and write twelve rows to `controls.csv`

    j,B,sites,lower,bits,scaled

Give the site count and the least s
with Mˢ≥B+1. For bits use the least
nonnegative b with 2⁻ᵇ≤.0008/N in
radians. Give N·78/B² rounded **up**
in units of 10⁻¹⁸. Predict that the
lower bound stays below the site count
and the rounded value below .005 in
every row.

The driver will use exact fractional
turns and search all candidate angles
around the circle. The checker will
extract digits with integer quotients
and bound the rotated comparisons in
degrees within each sector, including
both controls. Use Fibonacci recurrence
versus matrix powers and independent
integer bounds on the costs. Use standard
Python only. Compare every row by default
and print additional details under
`--details`. Retain all misses.
