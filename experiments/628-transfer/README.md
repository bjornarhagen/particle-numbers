# 628 · A conserved answer from a traveling launch

**A wave can acquire a direction
from one encounter, then use it
to report a fresh bit in its own
momentum.** Once the second source
leaves, the answer is conserved.
No late observation clock is needed.
The two contact durations still
require control, and the small-time
margin scales as the **tenth power**
of the fresh contact time.

This held on the short primary test.
It failed at some longer delays.
One reversal even suggests a pair
of indistinguishable momentum readings
at exactly the same delay.

## What the two waves supply

Use the [623 equations](../623-observer/)
on the length 96 ring with period six.
There C is a real observer, v a
complex source, U=C² and I=|v|².
Here the first wave is a traveling
launch with a real profile. Put
k=π/3. Initially

    C=1,    C_t=0,
    v=V=(1+cos(kx))/4,    v_t=−r V′,    r=±1.

The velocity gives the instantaneous
translation direction. The profile
is free to deform. There is no
second reference wave. Instead the
calibration source must physically
supply the direction r.

1. Interact for h=t²/4 and discard
   that source.
2. Evolve C freely for an unknown
   delay d. Keep its displacement
   and velocity. No readout or
   control action uses them.
3. Interact for duration t with a
   fresh source of orientation θ
   and independent bit s, as in 623,

       v=A exp(iθ kx+iφ),   v_t=i s ω v,
       ω=√(1+k²+16A²).

4. Release and read C alone.

The main hypothesis is **r=θ**.
A mismatch should reverse the answer.
Without such a link between the
directions, conjugating the fresh
source would again confound θ and s.
An arbitrary translation of the first
wave and an independent phase φ of
the second are harmless. Translating
a plane wave only changes its global
phase and the momentum is translation
invariant.

## Rule and result

Angle brackets denote spatial mean.
The signed observer momentum P and
the preset threshold μ are

    P=−⟨C_t C_x⟩,   q=V²,
    μ=h⁴ ⟨(q′)²⟩/3 = 5 k² h⁴/1536.

Read + when |P|<μ and − when |P|>μ.
No trial-specific estimate of μ is
made. During contact P_t=⟨I U_x⟩
by integration by parts. During
free evolution P is conserved.
Spatially uniform switching does
not change it instantaneously.

**Theorem.** For any fixed compact
delay interval inside (0,∞), and
A in any fixed compact positive
range, this rule gives rθs for all
sufficiently small t>0. More precisely,
with J=θ kωA² and
L_d=sin(d√(2−∂xx))/√(2−∂xx),

    (μ−|P|)/(h²t⁶) → (512/720) r s J ⟨[(L_d q)′]²⟩.

This is a uniform limit on those
ranges. The required smallness and
margin can depend on the ranges.
The finite trials use specified
instrument floors in addition to
the sign test.

### 1. Direction acquired before the probe

Use ordinary launch time derivatives
of C. At the first contact start,

    C₂=−2q,    C₃=2r q′.

The order-three contribution to P
vanishes because ⟨q q′⟩=0. At order
four the two terms of −⟨C_t C_x⟩ give

    −⟨C₂ C₃′/6+C₃ C₂′/4⟩ = r ⟨(q′)²⟩/3.

Time reversal combined with spatial
reflection preserves the launch,
and P is invariant under these two
operations together. Thus its odd
Taylor coefficients vanish. The
value entering the fresh contact
is P₀=r μ+O(h⁶) for every delay.

Write S,U₁ for U and its time
derivative at the fresh start.
The initial kick to C_t is −2hq
to first order. Linearizing the
free evolution about C=1 gives

    S = 1−4h L_d q + O(h²),
    U₁ = −4h cos(d√(2−∂xx)) q + O(h²).

Both first variations are even
in x. These estimates include
the spatially constant terms.
As in [623](../623-observer/),
smooth local dependence of the
wave equations near the bounded
reference solution gives the needed
mixed expansions through any fixed
finite order on bounded delay
intervals. In particular all uses
of the mean and spatial derivatives
below are uniform there.

### 2. Check the sign-independent recoil

Let P_e and P_o be the half-sum
and half-difference of the two fresh
responses at fixed θ. The true P is
P_e+sP_o. This decomposition is for
analysis alone. At h=0, C stays
uniform with this probe, though its
mean evolves. The identity

    P = −⟨(C_t−⟨C_t⟩) C_x⟩

implies P=O(h²) with any fixed
number of probe time derivatives.
At order h² only the first variations
of C appear. Their launch data
are even, so reflection together
with carrier conjugation exchanges
the two bit cases at that order.
Their momenta are opposite. Thus
P_e=O(h³), also for its derivatives.

A stronger cancellation is needed
at small probe times. The first
intensity derivatives of the fresh
source are

    I₁=0,    I₂=−4A²(S−1),    I₃=−4A² U₁.

These follow by differentiating the
carrier equation at the plane-wave
launch. Use P_t=⟨I U_x⟩. The
constant term I₀ gives zero after
averaging at every time. At second
order in time ⟨I₂ S′⟩=0. At third
order the rate coefficient is

    ⟨I₂ U₁′/2 + I₃ S′/6⟩ = (4A²/3) ⟨S′ U₁⟩.

But at that launch

    ⟨S′ U₁⟩ = −4P₀ + 4⟨(C²−1) C_x C_t⟩ = O(h⁴).

Indeed the order h³ term of the
last product has one odd and two
even factors. Integration of the
rate, with the O(h³) derivative
bound on P_e controlling the
remainder, now gives

    P_e = P₀ + O(h⁴t⁴+h³t⁵).

The mean motion therefore does
not create a larger competing
term in this protocol.

### 3. The sign-dependent exchange

As [621](../621-offset/) gives for
a plane-wave probe, the first odd
coefficient of the source intensity
is −32 J S′ at derivative five.
This calculation requires no symmetry
of the observer. Therefore

    P_o = −32 J ⟨(S′)²⟩ t⁶/720 + O(h²t⁷).

In the rate equation all earlier
terms are common to the signs. At
order five the new odd intensity
multiplies S′. The O(h²) derivative
bound supplies the extra factor
in the remainder. Substituting S
gives the stated result since

    P = r μ − (512/720) s J h² t⁶ ⟨[(L_d q)′]²⟩
        + O(h⁶+h⁴t⁴+h³t⁵+h³t⁶+h²t⁷).

With h=t²/4 the remainder is
O(t¹¹), while μ has order t⁸
and the new term order t¹⁰.
Hence sign(P)=r for small t and
taking the absolute value multiplies
the change by r. The physical
magnitude has combined the stored
orientation with the fresh signal.

### 4. Two modes avoid a common zero

The nonconstant terms in q are
cos(kx)/8 and cos(2kx)/32.
The mean squared gradient in the
limit is the sum of two positive
weights times sin²(Ω_n d), with
Ω_n=√(2+n²k²) for n=1,2.
Their ratio of frequencies is
irrational. A rational ratio would
make k² rational by squaring and
solving the resulting linear equation.

For completeness, π² is irrational.
If π²=u/v with positive integers,
let f=vⁿ xⁿ(π−x)ⁿ/n!. Every even
derivative at 0 is an integer by
expanding the polynomial. Indeed
the exponent of π there is even
and the factorial ratio integral.
Symmetry gives the same at π.
Repeated integration by parts makes
∫₀^π f sin x dx an integer. Yet
it is strictly positive and bounded
above by 2(u/4)ⁿ/n!, tending to zero.

Both sine factors thus cannot vanish
at the same positive d. Continuity
gives a strictly positive minimum
on each stated compact interval.
This completes the proof, without a
uniform claim over unbounded delays.

## Finite tests and failures

The [plan](PLAN.md) primary test
took t=.125,.25 and d=.25,.5,1,
two A values and both signs per bit
and orientation. The [table](tests.csv)
gives all 48/48 matched labels and
48/48 predicted reversals on mismatches.
The smallest raw distance from the
threshold was about 2.02 × 10⁻¹⁵.
The fixed undecided band was 10⁻¹⁶.
A larger floor costs successes.

Including all ten delays gives the
following matched results. Each row
has 80 trials. The last column
compares the intended sign using
the *measured* magnitude before
the probe as a threshold instead,
with zero undecided band. This is
an offline diagnostic that would
require extra information.

| t | Correct | Wrong | Undecided | Correct with 10⁻¹² floor | Measured sign correct |
|---:|---:|---:|---:|---:|---:|
| .125 | 78 | 0 | 2 | 0 | 80 |
| .25 | 76 | 4 | 0 | 64 | 72 |
| .375 | 76 | 4 | 0 | 74 | 72 |
| .5 | 72 | 8 | 0 | 72 | 72 |
| .75 | 70 | 10 | 0 | 70 | 72 |

All wrong matched labels were s=−1.
For the most precise rule at t=.125,
the two undecided rows were at
d=3.5 and A=.18. Simply measuring
the actual pre-probe magnitude
would not fix the later failures.

### A reversal even at fixed preparation

At t=.25, r=θ=1 and A=.25 the
preset threshold is .212773 in
units of 10⁻⁹. Here are the signed
momenta in the same units.

| d | Before | After s=−1 | After s=+1 |
|---:|---:|---:|---:|
| .5 | .212664 | .224109 | .201092 |
| 3.5 | .212664 | .212457 | .212742 |

At 3.5 the grating is weak. The
order reverses and the preset
threshold puts **both** bits on the
same side. If the computed endpoint
orderings hold in the continuum,
continuity in d gives a delay
between them where P agrees exactly
for the two bits. No threshold or
other function of P alone could
separate that pair. This is numerical
evidence. The crossing has not
been certified.
There is no contradiction with the
small-time theorem at fixed delays.

### Preparation and stability controls

With matched settings at t=.25,.5
and d=.5,1.75, resetting C gave
8/16 correct. Training with the
same V but zero speed also gave
8/16. Neither preparation supplies
the required direction in momentum.
Changing V and V′ by a common factor
.99 or 1.01 without recalibrating
gave 12/16 and 14/16. The leading
threshold depends on the **fourth
power** of that factor. Its relative
precision must improve as t decreases
because the change is two orders
smaller than the baseline.

### Checking the earlier reversal mechanism

The separate [24 controls](controls.csv)
used 623's original standing pattern,
h=t²/4 and d=π/Ω−βt. They check the
[near-node argument](../623-observer/README.md#why-the-sign-can-reverse).
With r=θ and its spatial contrast M,

    sM/(h² t⁸) → [128 |J| q₀/(720·16)] (β²−β+1/8),

where q₀=(2−r)k. The calibration
wave has grating velocity h/4 at
the node to first order. Every sign
agreed. At β=1/2 all eight sM
were negative. At β=0 and 1 all
16 were positive. Several absolute
M values are below 10⁻¹⁵. This
is a numerical check of the reversal,
well below the original 623 sensor
floor on these short contacts.

## Costs and checks

Record preparation and clearance of
both sources and the switch work as
in [623](../623-observer/README.md#physical-and-computational-costs).
For the two rows in the crossing
example calibration had mean source
energy .07138 and switch work
+.09375 then −.09365. The source
left with .07147. The observer kept
about 8.34 × 10⁻⁶. Fresh source
energy .13104 became .13101 or
.13106 on release. Energy alone
does not explain the signed changes.
Momentum gained by C comes from the
source. There is no direct path
between the two sources in the
scheduled calculation.

Only one scalar is retained for
the answer. Reading it still takes
the spatial average of the product
of a signed velocity and gradient.
The tiny difference of its magnitude
from a precisely known threshold
sets the precision cost. Measurement
feedback, clock hardware and the
cost of realizing a global momentum
measurement are not simulated. The
conserved record here does not
contradict [620](../620-latch/).
The new conserved quantity is
established before the fresh link
is removed by an external schedule.

Use NumPy and the adjacent 623
scripts. Run `python3 transfer.py`
and `python3 check.py --details`.
The first attempted driver stopped
before writing tables because a
common plane wave had only one row
for a two-sign batch. Explicit
broadcasting fixed this. The replay
already built both rows separately.

The Fourier solver used 64 and 128
samples with 256 and 512 steps per
unit. The independent real-field
finite-difference replay used 72
and 108 samples with those rates.
Both tested total balances on the
contacts and free propagation,
including one additional free unit
after release. On fine grids the
largest energy and momentum discrepancies
were below 1.7 × 10⁻¹³ and
1.1 × 10⁻¹⁵ for Fourier, and
3.2 × 10⁻¹⁴ and 1.4 × 10⁻¹⁶
for finite differences.

For the scaled tests, refinement
changes were below 3 × 10⁻⁷ and
7.3 × 10⁻⁸. Cross-check gaps were
below 10⁻⁷. For the scaled standing
controls the three figures were
3.5 × 10⁻⁷, 9.5 × 10⁻⁶ and
8.2 × 10⁻⁶. The fine decisions
agreed. These checks do not certify
the weakest raw margins. The exact
post-release conservation follows
from the equations.
