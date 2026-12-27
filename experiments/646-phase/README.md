# 646 · The receiver runs on a changing clock

**The receiver's own motion
predicts the timing bias.** A
negative first timing error made
[639](../639-copy/) and
[640](../640-margins/) fail earlier
than an equally large positive one.
The first pulse initially pushes
C below one. The receiver rotates
more slowly while C is low. An
early second pulse adds to that
delay. A slightly late pulse can
undo part of it.

The correction predicted from
the equations agreed with all
but three of 3,969 nonlinear
decisions in the [controls](controls.csv).
It depends on the launch settings.
A simpler fixed delay improved
some counts but also turned
successes into failures.

## Exact change of variables

In the [632 equations](../632-contrast/)
C″=C(1−C²−2I) where I is the
instantaneous interacting source
intensity, zero in a gap. Set

    Ω=√2,    V=C′+iΩ(C²−1)/2.

Direct differentiation gives

    V′=C(iΩV−2I),     |V|²=2E.

Here E is receiver energy excluding
the interaction. For C>0 we can
measure time in the coordinate
τ with dτ=C dt. In that coordinate
V rotates at fixed rate Ω and
receives the drive −2I. Equivalently,
starting at C=1 at rest, the
following integral is exact,
even in ordinary time.

    V(t) = −2 ∫₀ᵗ exp(iΩ[τ(t)−τ(r)]) I(r) C(r) dr.

This explains how both the phases
and the pulse weights change.
Computing τ requires C. The
source producing I also responds
to C. For the small-duration
analysis C stays positive by
continuity on bounded time
intervals. The identity in
ordinary time needs no such
assumption.

## A predictor from just the launches

Use 639's settings, with δ=.01,
X=Y−s, Z=gY, g=1/32. Contact
starts are 0,d,d+f, where
d=π/Ω+u and f=π/Ω+v. Each
contact lasts h in ordinary time.
The released score is
R=|V|/(2δh). In the linear
approximation one short pulse
δX at time zero contributes

    C(t)−1 = −Ωδh X sin(Ωt) + O(h²)

after it ends. This follows from
the initial velocity impulse
−2δXh and Ω²=2. Add the shifted
second pulse term starting at d.
Replacing each finite drive by
its initial impulse changes the
displacement by O(h²) over bounded
times, including during contact.
Indeed the displacement from the
new pulse is itself O(h²) there.
The remaining free nonlinear terms
are quadratic or higher and C−1
is O(h).

The rotating source starts each
contact with I′=0. Its equation
gives I″=4(1−C²)I at launch,
hence O(h). Bounded third
derivatives then give I−I₀=O(h³)
during that contact. Even driving
the receiver with a prescribed
constant intensity would give
the same first-order corrections
and the same shift derived below.
Detecting recoil requires a
different test, as discussed
in [642](../642-separation/).

Integrate C over each interval
to find the two start spacings in
receiver time, through first order.

    D=d−δh X(1−cos Ωd)
    F=f−δh [X(cos Ωd−cos Ω(d+f))+Y(1−cos Ωf)].

The weight in the integral for
each pulse is proportional to
the incoming intensity times C
at its start, since C′=O(h).
The three corrected levels are
X and

    B=Y[1−Ωδh X sin Ωd]
    A=Z[1−Ωδh (X sin Ω(d+f)+Y sin Ωf)].

Inside each contact the phase
advances by Ωh+O(h²). Averaging
its rotation gives the same unit
phase to first order for all
three contributions. Taking a
magnitude removes it. Therefore

    R = |A+exp(iΩF)(B+X exp(iΩD))| + O(h²).

The unsquared score need not be
differentiable when its argument
vanishes. Work with R² instead.
The five interval flows are
smooth jointly in h,u,v near
h=0, as in [635](../635-delay/).
V vanishes identically at h=0,
so integrating its h derivative
extends V/h smoothly there.
Consequently R² is smooth. The
formula above fixes the terms
of degrees 0 and 1 in its Taylor
expansion in h for every u near
zero. Taylor's theorem applied
to the u derivative gives the
same O(h²) remainder order after
differentiating the square.

## How far does the minimum move?

Take s=0,v=0, so X=Y. Write W
for the complex expression in
the predictor. At u=0 we obtain

    W = Z−2iΩδh Y² + O(h²)
    Wᵤ = iΩY + Ω²δh Y(Y−Z) + O(h²).

Thus ∂ᵤR² at u=0 equals

    2Ω²δh Y[Z(Y−Z)−2Y²] + O(h²).

At h=0 we have R²=Z²+
2Y(Y−Z)(1−cos Ωu), so the
curvature at u=0 is 2Ω²Y(Y−Z)>0.
By the implicit function theorem
the local minimum continues
smoothly, with

    u* = δYh k + O(h²),
    k = 2/(1−g)−g = 2.033266129…

Correcting only the phase predicts
2 instead. This is a local result
for the unchanged case. It need
not optimize all decisions.

The [probe table](tests.csv)
samples around zero with spacing
aδYh for a=3 and 6. The vertex
of a fitted parabola through three
points estimates u*/(δYh). The
centered differences estimate the
slope and curvature with errors
O(h²), so the scaled estimate
converges to k with O(h) error.

| h | Spacing 3 range | Spacing 6 range |
|---|---|---|
| 1/512 | 2.033525 to 2.034046 | 2.033525 to 2.034043 |
| 1/64 | 2.035252 to 2.039456 | 2.035226 to 2.039222 |
| 1/8 | 2.043695 to 2.079658 | 2.042049 to 2.064775 |

Both short estimates were within
.000781 of k and closer to it
than to 2 at all seven Y values.
The two estimators diverge at
longer durations. To reproduce
the short ranges and worst errors
in Python, use the stored R column.
Its common scale cancels.

```python
import csv

with open("tests.csv") as f:
    scores = {(int(r["y8"]), int(r["a"])): int(r["R"])**2
              for r in csv.DictReader(f) if r["j"] == "1"}
for step in [3, 6]:
    estimates = []
    for y in sorted({y for y, a in scores}):
        l, c, r = [scores[y, a] for a in (-step, 0, step)]
        estimates.append(step*(l-r)/(2*(l+r-2*c)))
    print(step, min(estimates), max(estimates))
    for target in (2, 64/31-1/32):
        print(target, max(abs(e-target) for e in estimates))
```

## Predicting the full response

The [plan](PLAN.md) fixes both
clock errors and all offsets.
Each row below summarizes the
maximum absolute error in the
score over 567 control cases.
Bare uses the leading impulse
sum. Time replaces only d,f.
Area replaces only Y,Z. Both
applies all four replacements.

| h | Bare | Time | Area | Both |
|---|---:|---:|---:|---:|
| 1/512 | .006793 | .0001272 | .006736 | .000003855 |
| 1/256 | .013619 | .0002604 | .013503 | .00001547 |
| 1/128 | .027364 | .0005454 | .027132 | .00006224 |
| 1/64 | .055209 | .001190 | .054739 | .0002505 |
| 1/32 | .112149 | .002788 | .111187 | .0009986 |
| 1/16 | .230037 | .007230 | .227975 | .003955 |
| 1/8 | .476845 | .020472 | .471893 | .015263 |

At the shortest duration the
error with both corrections was
below .001 and fell by a factor
of about four on halving h.
Across all 3,969 cases the four
predictors disagreed respectively
with 163, 5, 164 and 3 actual
receiver decisions. A predicted
decision can agree and still be
wrong about the true label. Most
of the improvement came from
timing alone.

## A fixed correction without seeing Y

Add δMh k to the first interval
for every trial, using M=8 or 12
from the known input range. The
second interval stays fixed for
each prescribed disturbance. This
requires the ability to delay both
later launches together, with a
known h and δ. It has no access
to C, Y or the label. At h=1/64
these delays are about .002542
and .003812 respectively. All
other inputs and the external
energy thresholds stay unchanged.
These are **misses** against the
true labels per 189 cases.

| h | No correction | M=8 | M=12 |
|---|---:|---:|---:|
| 1/512 | 6 | 6 | 6 |
| 1/256 | 6 | 6 | 6 |
| 1/128 | 8 | 6 | 6 |
| 1/64 | 9 | 6 | 6 |
| 1/32 | 8 | 8 | 7 |
| 1/16 | 12 | 9 | 7 |
| 1/8 | 19 | 7 | 7 |

The improvement depends on the
timing distribution. For example
at h=1/64 with X=Y=12, v=0
and nominal u=±.0205, here are
the measured scores.

| Offset | Negative u | Positive u |
|---|---:|---:|
| None | .55284 | .46713 |
| M=8 | .52245 | .49362 |
| M=12 | .50790 | .50768 |

The last correction almost removes
the asymmetry and makes **both**
answers wrong. Unchanged needs
R below .5. A better-centered
response can still cross the
threshold at either end.

## Verification

Run `python3 phase.py` then
`python3 check.py --details`
with standard Python and the
632 and 639 folders alongside.
The scripts use [639's radial and
intensity solvers](../639-copy/)
at both resolutions. The replay
predictor accumulates each kick
and its change to the clock
recursively in complex form.
The driver uses the explicit
formulas above.

Across 245 probes and 3,969
controls every nonlinear decision
agreed, including those from
stored energies. The closest
score distance to a threshold
exceeded .000371. Maximum absolute
refinement and cross-solver changes
were below 4.7×10⁻¹¹ and 4.3×10⁻¹¹.
Energy errors were below 6.4×10⁻¹⁶
and angular invariant errors below
1.4×10⁻¹⁷. In the scaled location
estimate the maximum change from
Taylor refinement was 3.57×10⁻⁶,
from comparing the stored scores
to the fine Taylor replay 2.10×10⁻⁶,
and from rounding the fine Taylor
scores 9.51×10⁻⁸ or less.

These are numerical checks on
deterministic grids with repeated
inputs. The changing clock follows
from the equations. Neither the
identity nor the fixed timing
adjustment demonstrates learning.

## Post hoc addendum · The next term

After seeing the location estimates
we asked why the residual was still
positive. Reversing time gives a
second coefficient without solving
the contacts to higher order.
Again take X=Y, v=0. Write
w=δYh. For the local minimum,

    u*(h) = k w + 3π w²/(2√2) + O(h³).

This is a derivation prompted by
the data. It was **not** in the
frozen plan.

### Reversing the two gaps

Let F(t) be free receiver evolution
and P(h) one contact followed by
discarding the source. Suppress the
fixed input level of each P. For
S(C,p)=(C,−p),

    S F(t) S = F(−t),     S P(h) S = P(−h).

For the latter choose the launch
phase zero without loss of
generality. Time reversal followed
by complex conjugation restores
the freshly prescribed source and
its imaginary velocity. The sign
of h is a mathematical continuation,
never a requested laboratory step.

For small free orbits write V=r exp(iθ),
r²=2E. Then θ′=√2 C and
C=√(1+√2 r sin θ) on the positive
branch. The free period is

    P_free(E) = ∫₀²π [√2 √(1+√2 r sin θ)]⁻¹ dθ
              = 2T + 3π r²/(4√2) + O(r⁴),
    T=π/√2.

Expand the integrand in r and
integrate. Odd powers vanish and
the integral of sin² is π. The
period extends smoothly in E to
the equilibrium.

Call the excess periods after
the first and second contacts
p₁=P_free(E₁)−2T and p₂=P_free(E₂)−2T.
Write L(h,u,v)=R². Reversing
every evolution with S preserves
the initial rest state and the
final energy. The first reversed
gap lasts −T−u+h. Add one free
period without changing the state
to get T+(p₁−u)+h. This is the
gap for signed duration −h and
first offset p₁−u. The next
reversed gap likewise becomes
T+p₂+h. Consequently

    L(h,u,0)=L(−h,p₁−u,p₂).

The first release has r²=4w²+O(h⁴)
by the initial impulse and evenness
in h. Therefore p₁=3πw²/√2+O(h⁴).
For u=O(h) the first two leading
kicks cancel to order h, so the
actual second V is O(h²) and its
u derivative O(h) by smoothness.
This gives p₂=O(h⁴) and
∂ᵤp₂=O(h³).

Differentiate the exact identity
at u=u*(h). Since p₁ is independent
of u and Lᵥ bounded, Lᵤ on the
right is O(h³). Changing its last
argument to zero costs O(h⁴).
The positive limiting curvature
bounds the distance to the nearby
minimum by O(h³), giving

    u*(−h)+u*(h)=p₁+O(h³).

Comparison of the smooth Taylor
coefficients proves the stated
second term.

### What the sample spacing changes

For either fixed step 3 or 6 the
probe spacing t=step·w is O(h).
The limiting L(0,u,0) is even
in u. Thus Lᵤᵤᵤ=O(h) throughout
|u|=O(h) by smoothness. The slope
from centered differences at zero
has error O(t²h)=O(h³). The
curvature error is O(t²)=O(h²),
and it multiplies a slope of
order h when computing the vertex.
The vertex therefore differs from
−Lᵤ/Lᵤᵤ at zero by O(h³).
Expanding the slope about zero
with the same third derivative
bound puts the true minimum within
O(h³) of that ratio too. Neither
spacing changes the coefficient
of w² in the estimated offset.

At Y=12,h=1/512 the new term
predicts .00078098 above k after
dividing by w. The stored probes
give .00078007 and .00077641.
The small remaining differences
are comparable with the numerical
sensitivity of these estimates.
Fresh tests would need new levels
and durations, with enough accuracy
to resolve the remainder after
division by w. The same data that
suggested the term cannot supply
an independent confirmation.
