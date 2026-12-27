# 632 · Comparing an unfamiliar wave to a new one

**The same observer can report
increase, equality or decrease.**
A first interaction makes it move.
Half a small-oscillation period
later, that motion opposes the push
from the second source. At release
the velocity gives the comparison.
The remaining free energy records
whether a change occurred and can
be read later.

The leading mechanism is subtraction
by a timed oscillator. There is a
genuine nonlinear interaction too.
It leaves a small residual even for
equal inputs. That residual can
cause false reports of change.

## What the sources and the reader know

Use [623's equations](../623-observer/)
without spatial variation. C is a real
observer, v a complex source and
I=|v|². For g=1 during contact
and g=0 during free flight,

    C″=(1−C²−2gI)C,
    v″=(1−16I−2gC²)v.

Start C=1 at rest. The first source
has unfamiliar intensity X. The
second source is freshly prepared
with Y. For each intensity Z use

    v=√Z exp(iφ),   v′=i√(1+16Z) v.

These phases can be arbitrary and
independent by rotation symmetry.
The numerical choices are 0 and π/7.
The speed is a preparation cost.
A control uses both sources at rest.

Both contacts last h. Their start
times are separated by T=π/√2.
Release the first source and carry
C,C′ through the free gap T−h.
There is no readout, decision or
adjustment between contacts in the
main protocol. Only the observer
is available at the end.

Take δ=.01 and compare Y−X=sδ
for s=−1,0,1. For **each**
Y=.04,.05,…,.12, include all three
labels with equal weight. Thus
observing Y alone gives at best
9/27 correct. The 11 possible
training values X=.03,…,.13 each
occur at most once per label.
An ideal X-only decoder could get
11/27. Always predicting change
gives 18/27 on the binary task.

* For direction read L=−C′/(2h)
  at release. Return its sign if
  |L|>δ/2 and zero otherwise.
* For change read free energy
  E=C′²/2+(1−C²)²/4 at any later
  time. Predict change if E>h²δ².
  Free energy is exactly constant
  after separation by differentiation.

These are two different final
measurements. The second discards
the direction. Both use a known
contact duration and a specified
minimum difference.

## The calculation

Put x=C−1 and p=C′. The estimates
hold uniformly for X,Y in compact
positive ranges. Over the bounded
intervals of interest the polynomial
equations give smooth dependence
on these parameters and h by local
existence and the variational
equations. Energy bounds prevent
escape. A zero source stays zero
and gives the same expansions
directly.

### First contact and return

At the start of the first contact,
I′=I″=0 by the imposed velocity.
Taylor expansion at its end gives

    x=−Xh²+O(h⁴),
    p=−2Xh+(2/3)X(1+X)h³+O(h⁴),
    E=2X²h²−X²(1+4X)h⁴/3+O(h⁵).

The next free equation is
x″+2x=−3x²−x³. Put Ω=√2.
At time T just before the fresh
encounter, the linear part gives
x=−Xh²+O(h³). Free flight lasts
T−h and cos(ΩT)=−1. The returning
displacement from x(h) contributes
+Xh², that from p(h) contributes
−2Xh². At an intermediate time u
measured from the first start,

    x(u)=−√2 X h sin(Ωu)+O(h²).

This follows by the free integral
equation. On a fixed interval with
x=O(h) the nonlinear force is O(h²).
Substitution into that force gives
the additional displacement at T,

    −(6X² h²/Ω) ∫₀ᵀ sin³(Ωu) du = −4X²h².

Extending the integral from h
back to zero leaves this coefficient
unchanged. Thus the pre-probe
displacement and speed are

    x₀=−(X+4X²)h²+O(h³),
    p₀=2Xh+b₀h³+O(h⁴),
    b₀=−2X/3−14X²/3−8X³.

For the speed use conservation of E
during the gap. Its potential at
this point is X²(1+4X)²h⁴+O(h⁵).
Equate coefficients using the positive
leading sign of p₀ from the linear
solution. At X=0 one has x₀=p₀=0.

### Second contact

During the probe let r be elapsed
contact time divided by h. We have

    x = h² F(r) + O(h³),
    F(r)=−X−4X²+2Xr−Yr².

The observer starts O(h²) from one
with O(h) speed. Hence it stays
O(h²) away on this short interval.
At C fixed to one the probe would
rotate uniformly at its launch
frequency. The actual force
difference from uniform rotation is
bounded by O(h²) plus a constant
times the source displacement from
that rotation. Integrating twice
gives a displacement of O(h⁴)
and I=Y+O(h⁴). Thus the observer
acceleration starts at −2Y+O(h²)
as used for F. More precisely,

    p′=−2Y−2(1+Y)x+O(h⁴).

At release this yields

    x=(X−Y−4X²)h²+O(h³),
    p=2(X−Y)h+b h³+O(h⁴),
    b=b₀+2(1+Y)(4X²+Y/3).

Here ∫₀¹ F=−4X²−Y/3. Therefore

    L=Y−X+O(h²),
    E/h²=2(X−Y)²+O(h²).

For fixed δ>0 the two thresholds
work for all sufficiently small h,
even on a continuous input range
where equality and changes ≥δ in
magnitude are the permitted cases.
For X=Y the more precise result is

    p/h³→4X²,     E/h⁴→16X⁴.

This explains a background that
increases with training intensity.

### Beyond a linear signal

Take the offline combination

    p(X,Y)−p(0,Y)−p(X,0)+p(0,0).

All four runs use the same schedule.
Any separate addition of the two
responses cancels exactly here.
Our formula instead gives
8X²Y h³+O(h⁴). The returning
−4X²h² displacement modulates the
fresh force. For h=1/32 the measured
mixed coefficient differed from
8X²Y by under .42% across the grid.
This check uses four trajectories.
The observer never forms that
combination during prediction.

The probe itself is also disturbed.
Its leading force difference from
uniform rotation is −4h² F(r)v(0).
Integrate twice and expand I to get

    I(h)−Y = −8Y h⁴ ∫₀¹ (1−r)F(r) dr + O(h⁵)
           = 8Y h⁴ (X/6+2X²+Y/12)+O(h⁵).

This extra intensity first feeds
back into p at fifth order. The
third-order mixed term already
exists if the second source is held
at fixed intensity. The leading
comparison needs only the timed
linear kicks. These distinctions
matter for interpreting the result
as physical adaptation.

## Tests and attempts to break it

The [plan](PLAN.md) gave the observer
no fitted constants. Below are
correct out of 27 [tests](tests.csv)
per h. Robust counts require correctness
even under additive error hδ/4 in
speed or h²δ²/4 in energy.

| h | Direction | Robust | Change | Robust |
|---:|---:|---:|---:|---:|
| 1/32 | 27 | 27 | 27 | 27 |
| 1/16 | 27 | 27 | 27 | 27 |
| 1/8 | 27 | 27 | 27 | 27 |
| 1/4 | 27 | 27 | 24 | 24 |
| 1/2 | 24 | 21 | 22 | 21 |

At h=1/8 the minimum margins in
L and E/h² were .00455 and
.0000461 approximately. The physical
margins are smaller by factors of
2h and h² respectively. At h=1/4
energy falsely reported change
for all equal pairs with Y≥.10.
At h=1/2 the analogous failures
began at Y=.08. The direction
mistook two increases for equality
and one equality for a decrease.

For the [controls](controls.csv)
each entry gives direction and
binary change correct out of 27.
The rules and thresholds stay fixed.

| Change | h=1/16 | h=1/8 |
|---|---:|---:|
| No first coupling | 9, 18 | 9, 18 |
| Reset after free flight | 9, 18 | 9, 18 |
| Train with .16−Y | 9, 17 | 9, 17 |
| Train with X+.01 | 9, 9 | 9, 9 |
| One full free period between starts | 9, 18 | 9, 18 |
| Advance by 1/16 | 27, 22 | 27, 21 |
| Delay by 1/16 | 27, 25 | 27, 27 |
| Advance by 1/4 | 22, 18 | 27, 18 |
| Delay by 1/4 | 14, 18 | 12, 18 |
| Fresh contact 5% shorter | 21, 20 | 21, 19 |
| Fresh contact 5% longer | 23, 20 | 23, 20 |
| Both sources initially at rest | 27, 27 | 27, 27 |

The .16−Y row uses the same
calibration for all labels at a
given Y. The X+.01 row measures
a genuine comparison to the wrong
quantity. Both are scored against
the intended task. The clock
matters. At arbitrary fixed spacing
d between starts the leading rule
instead has

    L → Y+X cos(√2d),
    E/h² → 2(X²+Y²+2XY cos(√2d)).

This follows directly by free
rotation of the first kick. Even
a perfect energy reading can
confound timing with change.
[635](../635-delay/) examines the
full released state.

## Costs and reproduction

The free source energy is
|v′|²/2+4(I−1/16)². At contact
add C²I to the sum of free energies.
Each switch on supplies this amount
and each switch off removes its
current value. Discarding a source
also removes its free energy from
the experiment. For X=Y=.08,
h=1/8 the training source cost
.092425. The switches added .08
then removed .079802. C carried
about .0001993 through the gap.
The second source cost .092425.
The final C energy was only
1.64 × 10⁻⁷ while I increased by
5.04 × 10⁻⁶. The table retains the
actual signed work and departing
source energies.

The small novelty signal requires
both velocity and displacement or
a direct energy sensor. A precise
release clock is additionally needed
for the sign measurement. These
calculations exclude hardware to
prepare, clear and schedule the two
waves, and to resolve the thresholds.
A fixed minimum change is part of
the task. This demonstration does
not infer a general learning rule.

Run `python3 contrast.py` then
`python3 check.py --details` with
standard Python. The driver evolves
complex amplitudes by RK4 at 384
and 768 steps per unit or finer.
The independent checker evolves
I, J=I′ and K=|v′|² directly by
Taylor series of degree 15 at
8 and 16 steps per unit or finer.

    f=1−16I−2gC²,   J′=2K+2fI,   K′=fJ.

The quantity IK−J²/4 is constant.
Its replay discrepancies were
below 7.5 × 10⁻¹⁵. Energy errors
were below 2.3 × 10⁻¹³ in the
driver and 2.8 × 10⁻¹⁴ in replay.
Maximum refinement changes were
below 1.2 × 10⁻⁹ and 2 × 10⁻¹¹.
Fine comparisons against the tables
agreed within 1.7 × 10⁻¹⁰.
Every decision matched. Each of
648 controls also checked energy
after three more free time units.
