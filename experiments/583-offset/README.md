# 583 · A charge correction transfers to new probes

**The corrected bit got every one of
5,070 decisions right at five probe
strengths outside the fit.** Two of
those strengths even lay beyond the
calibration range. This success depended
on the input pulses. Moving the first
pulse by just 1/8 could reverse the
ordering between the two sign products.

These are numerical results on a fixed
release grid. One sign reversal also
gives a conditional intermediate value
argument for an exact loss of information
in the scalar reading.

## Why charge is a candidate for calibration

Let b=1/n be the launch amplitude of
the single detector packet v and write
V=v/b. With the two pulses in u the
coupled equations become

    u_tt−u_ss = (1−|u|²−2b²|V|²)u,
    V_tt−V_ss = (1−2|u|²−16b²|V|²)V.

The launch of V no longer depends on b.
The interaction depends on b through
b². The detector charge has absolute
value |Q|=C b² with C=√5 J₁₆ the same
for all launches. As in [566](../566-invariants/),
J₁₆ is the integral of the squared
launch bump.

Use the released detector's energy E,
momentum P and energy density e. At t=16
take [573's measurements](../573-centroid/)

    A=E/|Q|,   B=P/|Q|,   K=(∫s e ds−tP)/|Q|.

These are unchanged since release.
All three have a common factor b²
canceling between numerator and
denominator. For example,

    A = ∫[(|V|²+|V_s|²+|V_t|²)/2 + 4b²|V|⁴] ds / C.

This scaling suggests trying a linear
correction in b². It does not make
the dynamics or a useful threshold
linear in b².

Keep the direction fitted in [580](../580-origins/).
Report matching signs for

    W=K−2.43A+10.12B > H(n),
    H(n)=−6.1879+.0055·(1/n²−1/54²)/(1/30²−1/54²).

This uses the two fitted thresholds
at n=30 and 54. It interpolates between
them or extrapolates outside them.
We use the known exact charge from
the launch in the threshold and the
numerically measured charge in A,B,K.
The comparison with a common threshold
uses −6.18515 throughout, still using
charge in A,B,K.

## Cases

Leave the first pulse sign positive
and flip the second. Actual shifts
and pulse heights in [tests.csv](tests.csv)
start from the following combinations.

| Base | Shift | First pulse | Second pulse |
| ---: | ---: | ---: | ---: |
| 1 | −5/8 | .68 | .71 |
| 2 | 0 | .73 | .66 |
| 3 | 3/8 | .66 | .73 |

For each n and each change, test all
three launches at 169 times q from
12.875 through 15.5, step 1/64. This
gives 507 matching and 507 opposite
observations. Every pair uses the same
launch and release time apart from the
sign. The [plan](PLAN.md) fixed the
reader and challenge cases in advance.

## Same pulses, new probe strengths

In the [summary](controls.csv), change 0
keeps the input pulses fixed. Here
“common” uses the fixed midpoint.
The signed margin is the smaller of
the lowest matching W minus H and
H minus the highest opposite W.
A positive margin tolerates additional
absolute score error strictly below it.

| n | Test | Errors with H | Errors with common threshold | Margin with H |
| ---: | --- | ---: | ---: | ---: |
| 24 | Extrapolate | 0 | 105 | .00032289 |
| 30 | Control | 0 | 30 | .00128050 |
| 36 | Interpolate | 0 | 0 | .00122361 |
| 42 | Interpolate | 0 | 0 | .00116197 |
| 48 | Interpolate | 0 | 2 | .00112202 |
| 54 | Control | 0 | 6 | .00109485 |
| 72 | Extrapolate | 0 | 11 | .00041923 |

The two controls gave 2,028 correct
decisions. At the three interior values
the charge correction beat the fixed
midpoint by only **two** cases out of
3,042. At the extrapolated values it
beat it by 116 out of 2,028. The
smallest margins occurred outside
the fitted range.

Do these data **require** a threshold
depending on charge? For a fixed W and
the matching-above convention, one
common threshold works exactly when
the smallest matching W exceeds the
largest opposite W. On the three
interior values alone the extremes
were −6.185678691304 and −6.186054409919.
So a common threshold chosen **after**
seeing them would also succeed.

On all seven n together those extremes
were −6.188554993723 at n=72 and
−6.179449884042 at n=24. Thus no one
threshold on W works there. Both
extremes are on previously untested
probe strengths. The same conclusion
holds if we exclude the two controls.
Within each n the situation is different.
All 507 matching scores exceed all
507 opposite scores. The value of the
charge correction is to place the
threshold inside each of these gaps
with no new fitting.

### Error scale on the grid

For independent errors of at most ε
in A,B,K the score error is at most
13.55ε. With exact H and the original
pulses, even ε=.00002 fits the smallest
margin. A shared charge error also
affects the threshold itself. If its
relative magnitude is at most η<1,
with all other raw integrals exact,
the error in W−H is bounded by

    |W| η/(1−η) + .0055 η / [n²(1/30²−1/54²)].

The first term comes from division by
the measured charge and the second
from threshold calibration. On this
grid |W|<6.3 and the coefficient of
η in the second term is below .013.
Thus even η=.00005 alone fits the
smallest margin on the nominal table.
This sensitivity calculation treats
the displayed data as the reference.
It does not bound simulation error.

## Trying to break it

Change one parameter of each first
pulse. For each n, change 1 moves
the pulse left by 1/8, change 2 right
by 1/8. Changes 3 and 4 decrease or
increase its height by .01. The second
pulse and detector stay fixed. The
last column gives

    gap = min W₊ − max W₋

across all releases and all three
base settings after that change. A
positive value means refitting just
the threshold could work on the group.

| n | Change | Errors with H | Errors with common threshold | Ordered pairs | Gap |
| ---: | --- | ---: | ---: | ---: | ---: |
| 30 | Left | 1 | 17 | 507 | −.00000072 |
| 42 | Left | 4 | 4 | 505 | −.00202608 |
| 30 | Right | 0 | 50 | 507 | .00337668 |
| 42 | Right | 0 | 0 | 507 | .00377721 |
| 30 | Height −.01 | 81 | 127 | 507 | .00277844 |
| 42 | Height −.01 | 87 | 72 | 507 | .00304161 |
| 30 | Height +.01 | 14 | 5 | 507 | .00245501 |
| 42 | Height +.01 | 15 | 19 | 507 | .00291075 |

Height changes often broke the
calibration, but within each group
there was still a gap. The two
directions moved it differently.
For n=42 decreasing the height
made 87 opposite cases read matching.
Increasing it made 15 matching cases
read opposite. A suitable threshold
for one direction need not work for
the other.

### A reversal even at identical settings

Take n=42, shift −6/8 and pulses .68,.71.
At the first two times, the matching W
was **lower** than its opposite on the
same launch and clock. Both decisions
were wrong in each pair. At the next
time the order returned.

| 64q | W₊ | W₋ | W₊−W₋ |
| ---: | ---: | ---: | ---: |
| 824 | −6.18757570 | −6.18554962 | −.00202608 |
| 825 | −6.18680464 | −6.18627503 | −.00052962 |
| 826 | −6.18602378 | −6.18698207 | +.00095829 |

**Conditional implication.** Suppose
the error in each measured A,B,K at
ticks 825 and 826 is ≤10⁻⁵, including
rounding. The error in W₊−W₋ is then
≤.000271. Both signs of the difference
persist. The coupled wave depends
continuously on time. Thus for some
common q between 825/64 and 826/64
the two products have exactly equal W.
Even a reader given that q and the
exact launch could not recover the
product from W alone. This says nothing
about equality of A,B,K separately.

At n=30 with the same shift the negative
gap is only −.000000716521. It involves
different release times, with the minimum
matching score at tick 992 and maximum
opposite score at 824. An error of just
3·10⁻⁸ per coordinate could already
make our overlap test inconclusive.
We do not treat this smaller overlap
as an established continuum result.

## Verification and limits

The [Fourier driver](offset.py) batches
the two signs. The [replay](check.py)
evolves them separately using the scaled
finite difference equations. Both use
the two spatial resolutions of [573](../573-centroid/)
and 128 then 256 time steps per unit.
The Fourier grid refinement changed
the coordinates by less than 1.67·10⁻⁸
on a repeat run. That run agreed with
the saved coordinates to 5.11·10⁻¹¹.
It found no decision changes with
refinement or between hosts.

The two programs use different formulas
for H. One adds a correction measured
from n=54 and clears the denominators.
The other interpolates from n=30 with
rational arithmetic. The [tables](PLAN.md#tables-and-verification)
round each coordinate to 10⁻¹⁰ before
forming W exactly in units of 10⁻¹².
All 7,605 pairs and 15 group summaries
are replayed.

The finite difference replay agreed
to 2.50·10⁻⁷ on the coarse grid and
1.54·10⁻⁸ on the fine grid in each
coordinate. It confirmed every fixed
decision and ordering. Both methods
passed the charge, energy and edge
tests. All forecasts held. No failures
appeared on the extrapolation cases.

These measurements do not guarantee
what happens between sampled releases
or at other strengths. Even perfect
transfer at every tested n would
leave the pulse sensitivity unresolved
for a detector with an unknown launch.

    python run.py 583
    python -B experiments/583-offset/check.py --details
