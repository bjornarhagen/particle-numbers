# 639 · A scrambled copy also works

**All four reported counts reproduced.**
The copy appears to work mainly by
shifting the origin of a measurement.
Even pairing the largest fresh signal
with the smallest reference worked on
the fresh, precisely timed grid. A
constant of the same mean intensity
had about twice the worst margin in the
short test. This is evidence against
the need to copy the new signal.

## What goes in

Keep [632](../632-contrast/)'s
spatially uniform equations and
the three externally scheduled
contacts of [636](../636-reference/).
Start C=1 at rest. A single contact
is one state update with an input
intensity I₀ and a duration h.

    v(0)=√I₀ exp(iφ),   v′(0)=i√(1+16I₀) v(0),
    C″=(1−C²−2|v|²)C,
    v″=(1−16|v|²−2C²)v.

During each gap remove the source
and set C″=(1−C²)C. The state
carried across boundaries is just
C,C′. Each new φ can be arbitrary
because multiplying that source
and its velocity by a common phase
does not affect C. Supply intensities
δX, δY, δZ with δ=.01, X=Y−s,
and s=−1,0,+1 for a decrease, no
change, increase. The proposed
Z is Y/32. The copy is a freshly
prepared source with the velocity
prescription evaluated at δZ.
This also changes its rotation rate.

The schedule uses Ω=√2. Start
contacts π/Ω+u then π/Ω+v apart
where v in a timing formula denotes
a clock error. Subtract h to get
the free gaps. No external device
reads C between contacts. We
supply the relation between the
second and third launches.

    train(X), free(π/Ω+u−h)
    probe(Y), free(π/Ω+v−h)
    reference(Z)
    E = C′²/2+(1−C²)²/4
    R = √(E/2)/(δh)

Below .5 report unchanged. Between
.5 and 1 report increase. Above
1 report decrease. Count ties as
misses. Only initial preparation
and subsequent scoring know s.
The energy is conserved after release.
The external reader needs that
energy, h, δ and two thresholds.

## Repeating the exploratory observations

An exploratory test supplied
the rule, proposed gain and prior
counts. The [replication](tests.csv)
uses 33 fresh-signal levels per sign,
Y=4,4.25,…,12 and h=1/64.

| First clock error | Second clock error | Correct | Linear correct | Decisions agreeing |
|---:|---:|---:|---:|---:|
| 0 | 0 | 99/99 | 99 | 99 |
| ±.02 | 0 | 194/198 | 196 | 194 |
| ±.4 | 0 | 66/198 | 66 | 198 |
| 0 | ±.4 | 198/198 | 198 | 198 |

At u=−.02 the nonlinear model
called four unchanged pulses
increases at Y=11.25,11.5,11.75,12.
At u=+.02 all passed. The linear
calculation missed Y=12 at *both*
signs of the error.

### The simple explanation

Replace the source by its launch
intensity during contact, discard
backreaction, and use the linear
oscillator q″+2q=−2I₀ with q=C−1.
We freeze this comparison before
the fresh tests. With W=q′+iΩq
we have W′=iΩW−2I₀. A constant
drive acting for h adds a velocity
impulse −2hI₀ multiplied by

    exp(iΩh/2) sinc(Ωh/2),     sinc(x)=sin(x)/x.

Earlier impulses rotate during the
intervals between launches. The
linear energy is |W|²/2. Its exact
score for equal rectangular contacts
is therefore

    sinc(Ωh/2) |Z−exp(iΩv)(Y−X exp(iΩu))|.

This is ordinary superposition.
At u=v=0 the limiting score
is |Z−s|. For any supplied
0<Z<.5 the three labels are
already in the right threshold
intervals. At u=0 a second timing
error only rotates s, whose
magnitude is at most one. A
first timing error rotates X,
as large as 13. At |u|=.4,
|Y−X exp(iΩu)|² equals

    s²+2XY(1−cos(Ωu)).

Here XY≥12, so even subtracting
the largest copy magnitude .375
leaves a limiting score above
one. Always answering decrease
explains the 66 hits.

## Trying to break it

The [holdout](controls.csv) uses
eight different Y values near both
ends of the range, all three labels
and 13 timing pairs in the [plan](PLAN.md).
Each column below gives counts
for h=1/64 then h=7/64. Robust
hits have the right answer even
if R changes by up to .1. This
is an output error budget.

| Reference Z | Clean /24 | All /312 | Robust /312 |
|---|---:|---:|---:|
| Y/32 | 24, 22 | 270, 257 | 260, 236 |
| Omitted | 18, 18 | 196, 182 | 99, 104 |
| Y/64 | 24, 24 | 277, 257 | 181, 167 |
| Y/24 | 23, 21 | 259, 250 | 234, 227 |
| Y/16 | 16, 16 | 213, 211 | 185, 182 |
| .25 | 24, 23 | 273, 256 | 259, 240 |
| √mean(Y²)/32 | 24, 23 | 273, 256 | 259, 240 |
| (16−Y)/32 | 24, 24 | 277, 254 | 240, 229 |
| Y/1024 | 24, 20 | 226, 216 | 102, 108 |
| Two-contact velocity | 24, 24 | 280, 281 | 280, 280 |

The velocity alternative reads
L=−C′/(2δh) just as the second
source leaves, before the next
free gap. Above .5 report increase,
below −.5 report decrease and in
between report unchanged. Use
the same .1 budget in L for this
row. Timing matters since the
velocity subsequently rotates.
The energy readout gives up the
sign but can wait after release.
The two sensors measure different
quantities. We have no conversion
between their hardware costs.

Mode 0 breaks down as follows.
The signs in each row go together.

| u | v | Short hits | Long hits |
|---:|---:|---:|---:|
| 0 | 0 | 24/24 | 22/24 |
| ±.01 | 0 | 48/48 | 45/48 |
| ±.03 | 0 | 43/48 | 43/48 |
| ±.4 | 0 | 16/48 | 16/48 |
| 0 | ±.4 | 48/48 | 45/48 |
| ±.02 | ±.4 | 48/48 | 46/48 |
| ±.02 | ∓.4 | 43/48 | 40/48 |

The prediction of perfect clean
timing **failed** at h=7/64. For
s=0 at Y=10.97 and 11.97, scores
.51014 and .58565 crossed .5.
The linear model got both right.
Overall it agreed with 287/312
long decisions, with maximum
absolute score difference .437
rounded up. At h=1/64 it agreed
on 310/312, above the planned 95%.
Maximum error was .05959 rounded
up. Both discrepancies were
unchanged Y=9.97, at (u,v)=(.03,0)
and (.02,−.4). The oscillator
called both increases and the
nonlinear model got both right.

Y alone always has balanced labels.
Some X values can eliminate one
or more answers. As a guard, each
X=5.03,6.03,9.97,10.97 occurs with
all three labels at every timing
pair. Separate these cases from
the remaining X values at the
edges of the two groups.

| Reader | Balanced X /156 | Edges /156 |
|---|---:|---:|
| Y/32 | 134, 127 | 136, 130 |
| Omitted | 95, 87 | 101, 95 |
| Y/64 | 139, 128 | 138, 129 |
| Y/24 | 131, 125 | 128, 125 |
| Y/16 | 105, 103 | 108, 108 |
| .25 | 136, 127 | 137, 129 |
| √mean(Y²)/32 | 136, 127 | 137, 129 |
| (16−Y)/32 | 138, 125 | 139, 129 |
| Y/1024 | 113, 107 | 113, 109 |
| Two-contact velocity | 140, 140 | 140, 141 |

These are deterministic stress
cases. Criteria rank the options
differently. Counts depend on
which errors we included and
how often. Identical first two
trajectories recur for each mode
and second timing error.

## Costs and precision

A fresh source with I₀=δZ has
free energy 1/64+12I₀² under
this launch rule. Switching it
on adds C²I₀. Switching off removes
the final C²|v|². The table gives
each term separately. For the
short holdout copy the averages
were .01570861, +.002500035,
−.002500037. For Z=.25 they were
.01570000, +.002500029 and
−.002500030. Matching mean energy
instead gives Z≈.26397. Reversing
Y in the copy preserves the exact
launch cost distribution. It can
change the switch work since C
depends on the earlier signals.
Omitting the source leaves no
third launch or switch cost. This
model does not price preparation
hardware, recovery of energy,
timekeeping or source storage.

With ideal timing the worst clean
short margins were .12059 for
Y/32, .24206 for .25 and only
.00395 for Y/1024. Even the
deliberate amplitude versus
intensity mistake passes the
clean short grid. The smallest
distance to either threshold over
all fresh R was .000003477 with
no copy. Its apparent ability to
separate some signs is fragile.
In the ideal short limit both
directions give exactly one when
Z=0. Raw energy thresholds are
2(δh)² times .25 and 1. At h=1/64
the first threshold is about
1.22×10⁻⁸. Reducing h by two
requires four times finer energy
resolution for fixed score margins.

## Numerical checks

Run `python3 copy.py` to write
both tables and `python3 check.py --details`
for independent replay. The
generator writes v=√I₀ r exp(iφ)
and conserves r²φ′=√(1+16I₀).
It composes drift and kick steps
to order six, at 128 and 256
steps per unit time. The checker
uses [632's intensity equations](../632-contrast/check.py)
and a Taylor series at rates 8 and
16. It compares energies directly
to thresholds and solves the
piecewise linear oscillator in
real coordinates. The generator
uses the complex sum above.

All decisions agreed between
numerical methods at both rates.
Maximum refinement discrepancy
was below 8.4×10⁻¹², cross-method
discrepancy below 5.1×10⁻¹²,
energy residual below 5×10⁻¹⁶
and angular invariant error below
1.5×10⁻¹⁷. Rounding E to the
stored units changed no decisions.
These are checks on this grid,
with no rigorous integration error
bound. The evidence supports a
designed threshold comparison.
There is no performance test
here of learning from experience.
