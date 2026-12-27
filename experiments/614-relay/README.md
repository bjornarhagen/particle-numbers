# 614 · A blank fourth wave reads parity from intensity

**One intensity comparison with
vacuum gives the sign product.**
Two input waves influence a common
mediator. A third leaf D couples
only to that mediator. D and the
mediator start blank, and the launch
energy is the same for all four
sign pairs. At the chosen time
matching signs put y_D² above one.
Opposite signs put it below one.

This result uses the homogeneous
reciprocal equations with fixed,
carefully chosen couplings. It
concerns distance in the interaction
graph. It does not test transport
across a physical distance.

## Design and selection

Use [611's equal-energy preparation](../611-star/).
Let x=y−1 for fields 1,2,D,B.
B is the mediator. G has diagonal 1
and symmetric entries −k between B
and each of the three leaves. All
other entries vanish. With powers
and ∘ denoting componentwise operations,

    U = 1−y²,     y″ = y ∘ (G U),
    E = ‖y′‖²/2 + Uᵀ G U/4.

Start at rest with y₁=√(1+2as),
y₂=√(1+2at) and y_D=y_B=1. Then
U=(−2as,−2at,0,0). Each input
costs a², the interaction initially
costs zero, and total energy per unit
length remains 2a². Removing either
the input links together or D's link
would leave D exactly at rest by
uniqueness. No link switches during
the trial. There is no intermediate
decoding or feedback control.

Choose positive odd integers p<m<q
with p²+q²=2m². Set

    c = 1−(p/m)²,   k = −e c/√3,    e=±1,
    ν = √2/m,       T = π/ν.

The eigenvalues of G are 1+c,
1−c and 1 twice. The energy is
positive away from its zero set.
The frequencies of the linearized
motion are qν, pν and mν.
All modes reverse at T. Linear
motion leaves D exactly blank at
that time even with the exact
square-root launch.

The [plan](PLAN.md) records a pilot
on four triples using 4096 midpoint
samples of the quadratic forces.
It suggested (p,q,m)=(7,17,13)
with negative k. We froze that
choice, added the opposite coupling
sign and tested the new triple
(23,47,37) before evaluating it.
Both worked for sufficiently small
a at negative k. One failed at
larger amplitude.

## Exact quadratic response

Let l solve the linear system from
the exact launch, and L from
X=(s,t,0,0) at rest. For fixed times

    x = l + a² W + O(a³),
    W″+2G W = Q(L),     W(0)=W′(0)=0,
    Q(L) = −G(L²)−2L ∘ (G L).

The remainder follows from the
integral equation as bounded below.
For odd n the limit of x_D(nT)/a²
is W_D(T), denoted R. For even n
it vanishes. To see this, set
θ=ντ for physical time τ. For a
force cos(uθ) cos(vθ) in a mode
with odd index j, its contribution
to displacement at T is

    J_j(u,v) = (m²/2) [1/(j²−(u+v)²)
                        + 1/(j²−(u−v)²)].

Indeed u,v are odd. Each sum or
difference has even frequency and
cannot resonate with j. At nT the
zero-start forced solution gives
the cosine difference 1−(−1)ⁿ.
Its velocity is zero there.

For any vector f let f̄ denote its
mean over leaves 1,2,D. The force
projections contributing to D are

    j=q       (f̄+e f_B/√3)/2
    j=p       (f̄−e f_B/√3)/2
    j=m       f_D−f̄.

Put A=cos(qθ), B₀=cos(pθ),
C=cos(mθ), Z=A+B₀, H=A−B₀.
For opposite inputs the linear leaves
are (sC,−sC,0), mediator zero.
The three projected forces equal
C² times −1−c/3, −1+c/3 and 2.
Writing u=c² gives

    R_opposite = −16u/[3(1−u)(9−u)] < 0.

It is independent of e. For matching
inputs, simultaneous sign reversal
does not change Q. For both positive
the linear leaves are
(Z+C,Z+C,Z−2C)/3. The mediator
is eH/√3. With f=Q(L), direct
substitution gives

    f̄ = −(Z²+2C²)/3 − 2c ZH/9 − e c H²/(3√3)
    e f_B/√3 = −c(Z²+2C²)/9 − e(H²+2c ZH/3)/√3
    f_D−f̄ = 4ZC/3−2C²/3+4c CH/9.

Apply each J to its projection.
For m=13 the result is exactly

    R_matching = 580795059200/4367349813519
                 + (e/√3) 346112000/161987679,
    R_opposite = −731161600/1145384163.

| (p,q,m) | Match, k<0 | Match, k>0 | Opposite |
|---|---:|---:|---:|
| 7,17,13 | 1.366585 | −1.100613 | −.638355 |
| 23,47,37 | 8.398580 | −2.671757 | −.373441 |

The output is a sign test. Its
magnitudes for the two classes
are unequal. The positive-k controls
put both below vacuum at leading
order. Even there a separate,
calibrated threshold could separate
the classes.

### Which couplings work?

A further simplification after the
tests gives a criterion for **all**
the specified odd triples. Combine
the fractions in J to get

    m²(j²−r²−s²)/[(j²−r²−s²)²−4r²s²]

for J_j(r,s). In the q projection
the factors on A²,B₀²,AB₀,C² are

    1/[3(1+c)], (3c−1)/[(1+c)(5c−3)],
    1/(3+5c), (1−c)/[(1+c)(3−c)].

Swap A,B₀ and replace c by −c for
the p projection. For the m projection
the factors on AC,B₀C,C² are
1/(3−c), 1/(3+c), 1/3. Substitution
and a common denominator give

    R_matching = 16u F_e(c) / [9(9−u)(1−u)(25u−9)]
    F_e(c) = 27−39u−20u² + 2√3 e c(9−u).

The apparent pole c=3/5 would need
q=2p, impossible for two odd indices.
It corresponds to the symmetric
resonance in [611](../611-star/).
Close approach can increase the
matching coefficient, as in the
second triple. The expansion holds
at each fixed triple. It supplies
no uniform error near the pole.

On (0,1), F₋ is strictly decreasing
and F₊ strictly concave. Both start
positive and end negative. Call their
unique roots c₋, c₊. Direct substitution
using 1.732<√3<1.733 places c₋ in
(.50,.52) and c₊ in (.96,.97).
No allowed c is a root since c is
rational and the √3 term is nonzero.
The opposite response is negative,
so the vacuum threshold works at
small positive amplitude exactly
in the following intervals.

| Coupling | Condition |
|---|---|
| k<0 | 3/5 < c < c₊ |
| k>0 | c₋ < c < 3/5 |

## Uniform clock and intensity tolerances

For (7,17,13) and negative k set
0<a≤10⁻⁶. We can tolerate time
T+h with |h|≤a^(1/4)/2 and additive
intensity error ≤a²/4. This statement
assumes exact launch and coupling.

Work through time 29, beyond T+h.
The matrix G has norm below 1.711.
The linear displacement response to
a force has norm at most 1.32 since
the lowest frequency exceeds 1/1.32.
The exact launch differs from aX by
at most .72a² as in 611. On the
ball ‖x‖≤1.5a the nonlinear terms

    N(x) = Q(x) − x ∘ G(x²)

have norm at most
1.711(3‖x‖²+‖x‖³)<12a².
Duhamel's formula gives

    ‖x−aL‖ ≤ (.72+15.84τ)a².

Since ‖L‖≤√2 this improves the ball
assumption, closing the estimate by
continuity. Replacing N by a²Q(L)
costs in force at most

    [15.4(.72+15.84τ)+5.8]a³

by the quadratic difference bound
3‖G‖(‖x‖+a‖L‖)‖x−aL‖ and the
cubic norm. Multiply by 1.32 and
integrate to 29. The displacement
remainder in x=l+a²W is below
140000a³≤.14a².

Also ‖W‖≤1.32·12·29<460 and
‖W″‖≤2·1.711·460+12<1600.
All W velocities vanish at T.
Thus ‖W(T+h)−W(T)‖≤800h²≤.20.

### Why the missing edge helps timing

The exact linear solution satisfies
l(T+h)=−cos(√(2G) h) x(0).
At D the constant term vanishes
because D was blank. The h² term
also vanishes because B was blank
and D has no direct input edge.
The entire odd part vanishes.
The h⁴ term is

    −k² [x₁(0)+x₂(0)] h⁴/6.

Using |x₁(0)+x₂(0)|≤2.01a and
bounding the remaining cosine error
by (2·1.711)³·1.5a |h|⁶/720 gives
|l_D(T+h)|<.004a².

Combining the bounds,

    |x_D(T+h)/a² − R| < .344.

The smaller absolute R exceeds .638.
Since y_D²−1=x_D(2+x_D), the
correctly signed intensity margin
exceeds .58a² before the allowed
error. At a=10⁻⁶ the guaranteed
clock range extends about .0158
either way, but a²/4 is only
2.5 × 10⁻¹³ of raw intensity.

## Detuning and larger clock errors

With time shift βa^(1/4) alone,
the fourth-order term adds
−k²(s+t)β⁴/6 to the limit of x_D/a².
With a common coupling change α√a
alone, let ω_q,ω_p be the nominal
symmetric frequencies. Their
derivatives in k are ∓e√3/ω_j
respectively. At the half-turn
cosines are stationary. The shifts
enter to second order and the dark
frequency stays fixed. The linear
D displacement is the initial leaf
mean times the difference between
the average symmetric cosine and
the dark cosine. This adds

    (s+t) T² α²/[4(1−c²)]

to the limit. Both predictions use
continuity of the quadratic response
for these vanishing shifts. We tested
the perturbations on separate axes.

## Tests and failures

The [192 scheduled readings](tests.csv)
use a=10⁻⁶, 10⁻⁴, .01 and .05.
At negative coupling, T and 3T
each gave 16/16 correct for the
chosen triple. Both gave 15/16
for the new one. At a=.05 with
(−,−) the new triple's normalized
intensity difference was −12.15
at T and −23.22 at 3T. The failure
is large despite the more favorable
matching coefficient in the limit.
At 2T the leading response vanishes.
The table marks normalized margins
of magnitude ≤10⁻⁷ as unresolved,
including many weak second readings.

In the [stress tests](controls.csv)
52/56 cases at each amplitude passed
both the sign and the .25 margin
tests. For both a=10⁻⁶ and .01
the largest tested |α|=1/16 broke
the (−,−) answer and |β|=3 broke
(+,+), for either direction of
perturbation.

The comparison needs a calibrated
vacuum level and a known read time.
For example, a fixed raw sensor error
can exceed the entire physical signal
as a shrinks. There is no intrinsic
reset, latch or timing detector here.
The input signs remain recoverable
from other variables. The dynamics
is reversible.

## Reproduction

Run `python relay.py` and
`python check.py --details` with
standard Python. The driver computes
the two rational parts of each
matching coefficient and the opposite
coefficient by exact fractions. The
checker independently decomposes all
ordered mode pairs and uses 50-digit
decimal arithmetic on the forced
oscillators. It also integrates the
full normalized equations by degree-16
Taylor series at 8 and 16 steps per
time unit. The driver integrates
the correction to the exact linear
solution by RK4 with steps at most
1/160 and 1/320.

Relative energy drift passed 10⁻⁶
in both methods. It stayed below
10⁻¹⁴ on both Taylor grids. Maximum
scaled driver refinement changes
were 1.27 × 10⁻⁷ for the scheduled
readings and 2.39 × 10⁻⁹ for the
stress tests. The two fine methods
agreed within 8.92 × 10⁻⁹ and
1.90 × 10⁻⁹ respectively. The
largest checked difference near the
zero threshold was 6.98 × 10⁻⁹,
below the guard band. These are
numerical checks of particular
launches. The uniform bound above
comes from the continuous equations.
