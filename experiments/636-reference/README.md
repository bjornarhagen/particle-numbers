# 636 · A third wave turns a distance into stored energy

**A fixed third pulse lets the
observer perform the reference
comparison itself.** Its free
energy at the end separates the
three labels from
[635](../635-delay/) up to the
same limiting first-clock uncertainty
as the full displacement and velocity.
There is no intermediate readout.

The new clock is a cost. If the
third pulse is also mistimed,
energy can become ambiguous even
when the previous two-coordinate
reading was sufficient.

## Setup and decision

Keep the dimensionless intensities
X=Y−s and 4≤Y≤12, with s=−1,0,1.
One intensity unit is δ=.01.
All contacts last h. Use the
[632 equations](../632-contrast/)
for the real observer C and fresh
complex sources. Start C=1 at rest.
For actual intensity Z each source
starts with v=√Z exp(iφ) and
v′=i√(1+16Z)v. Phases are arbitrary.

Supply three waves of intensities
δX, δY and 12δ. Start times are
separated successively by

    d₀+u,   d₀+v,    d₀=π/√2.

Here v in a clock formula means the
third timing error. Each free gap
is the indicated interval minus h.
The sources leave at the end of
their respective contacts. The
observer retains its displacement
and velocity throughout.

Only read the free observer energy
after the third release,

    E=C′²/2+(1−C²)²/4,    R=√[E/(2h²δ²)].

Its derivative vanishes exactly
during free motion. A sensor could
compare E directly to the squared
and rescaled thresholds without
computing a square root.

## The ideal final clock

Put Ω=√2. The first two short pulses
leave the scaled complex coordinate
of 635 with limit

    z=Y−X exp(iΩu).

After the third pulse it has limit

    W=12−z exp(iΩv).

This is free rotation followed by
a velocity impulse. Both limits are
uniform on compact parameter ranges
with positive start intervals, by
the same argument as in 635. Since
C−1 and C′ are O(h), the energy
score converges uniformly to |W|.

When v=0 this is exactly the desired
distance from 12. For |u|≤ε≤d₀,
R_s=12−s and c=cos(ε/√2), it lies in

    [R_s c, R_s].

Below ε=acos(119/169)/√2 these
intervals are disjoint. Their smallest
gap is 13c−12. Above this critical
width 635 gives distinct labels
with **identical two-contact states**
at positive small h. A common third
pulse applied after the same free gap
cannot distinguish those histories.
Thus with an exact new clock the
conserved scalar attains the sharp
small-duration timing limit. The
amplitude of the reference uses the
known upper bound on Y.

## How much can the third clock drift?

Now fix |u|≤ε=.4 and |v|≤η≤.1.
Write

    a=ε/√2,    b=√2η,    r=12−s.

For each label the **entire limiting
interval** of R is [m_s,M_s], where

    m_s=12 cos(a+b)−s cos a,
    M_s²=r²+576 sin²(b/2)
          +48r sin(b/2) sin(2a−b/2).

### Minimum

Set α=Ωu/2, β=Ωv. Multiply W by
exp(−i(β+α)). The components become

    12 cos(β+α)−s cos α,
    (2Y−s) sin α−12 sin(β+α).

The real part is positive and at
least 12 cos(b+|α|)−s cos α.
This lower bound decreases as |α|
increases from zero to a, as seen
by differentiation. Set α=a and
β=b to attain it. The imaginary
part can simultaneously vanish at

    Y=s/2+6 sin(a+b)/sin a.

Indeed b≤a/2 and sin x/x decreases
on this interval. The ratio is
between 1 and 3/2, so Y is allowed.

### Maximum

For given offsets W is affine in
Y, so its magnitude is maximized
at an endpoint. By conjugation we
can take β≥0. Write w=sin(β/2).
At Y=4 the triangle inequality gives

    |W|≤√(64+192w²)+4−s ≤ r+12w².

Its square is at most r²+456w².
At Y=12 direct expansion gives

    |W|² = r²+576w²−48r w sin(2α+β/2).

Here the sine increases throughout
the allowed angular range. Hence
α=−a maximizes this expression and
the cross term is then nonnegative.
This endpoint therefore dominates
the one at Y=4. Its maximum increases
with β, since the derivative of
sin(β/2)sin(2a−β/2) is
sin(2a−β)/2>0. Choose β=b.
The parameter box is connected and
the score continuous, so every
intermediate value occurs.

### Two timing limits

Use the [planned](PLAN.md) thresholds

    T₁=(11+12 cos a)/2 ≈ 11.26160,
    T₂=(12+13 cos a)/2 ≈ 12.24173.

Read +1 below T₁, −1 above T₂,
zero otherwise. These are midpoints
of the gaps at v=0.

The table gives the positive η at
which each condition reaches equality.
The numbers are numerical roots of
the limiting formulas. Each root
is unique by strict monotonicity of
the two endpoints. For each column
the gap is positive at zero and
negative at .1.

| Boundary | M reaches threshold | m reaches threshold | Intervals touch |
|---|---:|---:|---:|
| +1 to 0 | .02883836 | .04934979 | .03678881 |
| 0 to −1 | .02670239 | .04593779 | .03412384 |

For example the last row solves
M₀=T₂, m₋₁=T₂ and M₀=m₋₁.
Define the critical values by the
minima of the exact roots.

* The fixed thresholds tolerate
  about **.026702** error in the
  third clock. Below that value
  every limiting score is strictly
  on its correct side. Above it
  some allowed scores cross.
* A reader allowed to use the
  uncertainty bound and choose new
  thresholds can handle up to about
  **.034124**. Below that value
  classify by the separated intervals.
  Above it two intervals overlap
  with positive length. No reader
  of final free energy alone can
  separate all cases.

These are sharp short-duration
limits. For any fixed bound strictly
away from a critical value the
corresponding strict inequalities
persist for sufficiently small h.
In particular when there is strict
overlap, choose a value in the
interior of both intervals.
In each label's connected parameter
box the finite-h score takes values
above and below that value by
uniform convergence. Continuity
then gives **exactly equal** energy
at some two histories. This says
nothing about equality of the full
observer states after the third
pulse. No boundary claim at positive
h is needed.

## Numerical checks and practical failures

The [tests](tests.csv) used h from
1/64 to 1/4. At each timing setting
and each s, use Y=4,8,12. Thus the
same fresh inputs occur for every
label. A separate fourth site uses
the label-dependent critical Y
for the minimum calculation. It is
a check of extrema, excluded from
the balanced counts.

To stress readout precision require
the same correct decision for every
score perturbation up to ±.05.
Each nonzero |v| includes both signs.
The first interval error u takes
−.4,0,.4 throughout.

| Third error magnitude | Balanced correct | Robust | Fourth site correct | Robust |
|---:|---:|---:|---:|---:|
| 0 | 135/135 | 134 | 45/45 | 44 |
| 1/64 | 265/270 | 261 | 89/90 | 88 |
| 1/32 | 255/270 | 251 | 87/90 | 85 |
| 1/16 | 226/270 | 219 | 70/90 | 70 |
| .1 | 190/270 | 180 | 54/90 | 53 |

The forecast at h=1/64 passed.
The nominal balanced grid gave
correct signs even at h=1/4.
But its smallest distance to a
threshold fell from .219 at h=1/64
to .0225 at h=1/4. The limiting
timing bounds do not apply
unchanged to finite durations.
Even at v=1/64, h=1/8 and u=−.4
a fresh Y=12 and s=0 gave R=12.310,
mistaken for a decrease.

### How accurately must the reference be known?

In the [controls](controls.csv)
the final clock is exact but the
reference intensity changes. The
same frozen thresholds are used
for every row.

| Reference intensity | Correct out of 81 | Robust |
|---:|---:|---:|
| 0 | 27 | 27 |
| .1188 | 81 | 81 |
| .1212 | 80 | 79 |
| .114 | 57 | 55 |
| .126 | 51 | 45 |

The zero control is free propagation
through the third time slot, since
a zero source stays zero. Its score
lacks the large reference offset.
Its poor result with the frozen
thresholds is only a control. A
different decoder might extract
some information from that energy.

At small h changing the reference
intensity by .0012 changes the
limiting distance by at most .12
by the triangle inequality. This
fits inside the ideal threshold
margin. At h=1/8 the +1% case
already failed on s=0, u=−.4,
Y=12. The reference and the new
clock are both substantive costs.

### Energy and measurement costs

Each contact adds the current C²I
to the energy and removes the then
current value at release. The
[632 ledger](../632-contrast/)
also includes the outgoing source
energy. For example at X=Y=8,
h=1/16 and both clocks exact,
observer energy was about 10⁻⁸
before contact three. The reference
itself carried .188425. Switching
supplied .120024 and removed
.119912. The departing source had
.188425 to six decimals. Observer
energy after the pulse was .0001124.

The one extra prepared wave replaces
a two-coordinate calculation by a
final comparison to preset energy
thresholds. No feedback is needed.
Preparing an accurate reference and
a fresh pulse schedule is assumed.
The absolute energy resolution for
a fixed score margin must improve
as h². The reported work excludes
the apparatus for launching and
clearing sources, keeping time and
measuring free energy.

## Verification

Use standard Python and the adjacent
632 folder. Run `python3 reference.py`
and `python3 check.py --details`.
The direct complex-source calculation
uses RK4 at 256 and 512 steps per
unit or finer. The independent
intensity and speed calculation
uses Taylor series at 8 and 16.
Both checked the energy accounts
at all three contacts and free
conservation, including another
three time units after release.

Peak absolute energy errors were
below 3.3 × 10⁻¹³ for RK4 and
1.8 × 10⁻¹⁶ for Taylor. The
angular invariant discrepancies in
replay were below 2.1 × 10⁻¹⁷.
Refinement changes were below
2.3 × 10⁻⁹ and 4.7 × 10⁻¹²,
respectively. Cross comparisons
were within 1.6 × 10⁻¹⁰. All 1620
test and 405 control decisions
agreed. The driver bisects directly
on the two endpoint formulas.
The independent replay substitutes
the extremizing launches into the
three-impulse energy and bisects
on their actual limiting scores.
