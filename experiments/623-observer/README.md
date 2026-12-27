# 623 · Can the observer learn a source orientation?

**Yes, for a restricted family and
a short time.** A wave can use a
first encounter to make a new bit
readable at the second one. It keeps
the change in its own shape and
velocity. No numerical estimate of
the source is passed between runs.

There are important failures. The
stronger of two proposed readouts
already reversed on part of the
short test. Across the longer
stress grid neither beat chance
with the intended sign. The sign of
the observer's momentum also changed
with timing.

## What is unknown?

Use the [621 equations](../621-offset/)
on a ring of length 96. All data
repeat every six units. C is the
real observer, v the complex source,
U=C² and I=|v|². Contact has g=1.

    □C=(1−U−2gI)C,    □v=(1−2gU−16I)v.

An unfamiliar source has orientation
θ=±1. A fresh observation encodes an
independent bit s=±1. Put k=π/3.

    v=A exp(iθkx+iφ),   v_t=i s ω v,
    ω=√(1+k²+16A²).

Both signs are fair. A is .18 or
.25. The phase φ is arbitrary by
global rotation invariance. We used
π/7. The goal is s, the sign of
temporal phase rotation. The direction
of travel involves both θ and s.

**Chance bound.** Conjugating v
and its velocity flips both signs
up to a global rotation. Neither
operation affects C, even with
backreaction. With a preparation of
C independent of the two signs, the
entire observer movies for (θ,s)
and (−θ,−s) agree. Thus no decoder
of those movies alone beats 1/2 on
this balanced task. This also holds
for randomized independent preparations.

## The experiment

Start C at one at rest. First interact
for h=1/8 with a calibration source
of orientation r, prepared at rest
with a fixed reference added,

    v=[exp(i r k x)+exp(2ikx+iα)/2]/4.

The reference has a known spatial
direction. The fresh bit has yet to
be supplied. Discard the first source,
let C fly freely with g=0 for delay d,
then use the fresh source above.
All launches use the same rule. No
state measurement, reset or feedback
occurs between the two contacts in
the main protocol. These are externally
scheduled contacts in overlapping
fields. No spatial isolation claim
is needed.

For matched training r=θ. For a
mismatch r=−θ. Observe only C at
a time t after the new contact begins.
Use two fixed scores,

    ℓ=1.5,    ΔF(x)=F(x+ℓ)−F(x−ℓ),
    D = ΔU(0),
    M = ⟨U_t ΔU⟩.

Angle brackets mean spatial average.
Predict s by sign, with an undecided
band of ±10⁻⁹. Keep all trials. D
uses two simultaneous intensities.
M needs a signed time derivative,
spatially shifted comparisons and
an average of products. It is an
external readout. Neither score is a
learned fit.

## Why orientation becomes accessible

The first source intensity is
(5/4+cos(qx+α))/16, where q=(2−r)k.
Training writes a pattern with q=k
or 3k in C. For α=0 it is even by
reflection combined with conjugation.
A general α amounts to translating
this pattern by α/q since the source
changes only by a constant phase
after translation. The fresh plane
wave also absorbs any translation
into its global phase. Thus M is
independent of α **exactly**. D need
not be. The reference supplies a way
to encode orientation in the beat
frequency without knowing r.

Write S=U at the start of the fresh
contact and U₁ for its initial rate.
For small h the initial acceleration
of C in calibration is −2I. Hence
just after calibration C=1+O(h²)
and C_t=−2h I+O(h²) with I taken
at calibration launch. Linearizing
the following free wave about one
gives frequency Ω=√(2+q²) for the
mode cos(qx+α). For each bounded d,

    S = constant − (h/4) sin(Ωd) cos(qx+α)/Ω + O(h²),
    U₁ = constant − (h/4) cos(Ωd) cos(qx+α) + O(h²).

The constants in space are 1+O(h)
and O(h), respectively. All Taylor
estimates here may use any fixed
finite number of spatial derivatives.
These expansions follow on bounded
times by differentiating the wave
integral in h. The initial state
depends smoothly on the exposure time.
On any bounded neighborhood of the
reference solution the polynomial
sources are Lipschitz and repeated
differentiation gives linear equations
with bounded lower-order sources.
The integral estimate and Grönwall
bound the variations and remainders
as in [619](../619-movie/README.md#a-limit-on-noise-tolerance).

### Reading the new bit

Let J=θkωA². Define U_e and U_o as
the half-sum and half-difference
over the two fresh signs, so the
actual record is U_e+sU_o. Write
I_o similarly. The seventh-derivative
argument of 621 gives

    I_o = −32 J S′ t⁵/5! + O(t⁶),
    U_o = 128 J S S′ t⁷/7! + O(t⁸).

Primes here mean derivatives in x.
For this plane wave the launch
operator ∂xx−1−16A² gives eigenvalue
−ω². The change in the carrier
coefficient at launch is −2(S−1).
This is all the order-seven calculation
needs. The constant C=1 need not
remain stationary through the probe.

About a grating center U_e is
even and U_o odd. Indeed reflection
and conjugation preserve the trained
observer data and exchange the fresh
signs. At α=0 this gives D=2sU_o(ℓ).
The slope S′(ℓ) has sign r when
sin(Ωd)>0 and the first-order term
dominates. Thus D reads s for matching
sources and −s for mismatches, for
sufficiently small h then sufficiently
small t at d in [.25,.5].

For every α, reflection symmetry
and antisymmetry of Δ give

    M = s ⟨(U_o)_t ΔU_e − U_o Δ(U_e)_t⟩
      = 128 s J t⁶ ⟨S S′ ΔS⟩/6! + O(t⁷).

For a grating of amplitude b from
the expansion of S above,

    ⟨S S′ ΔS⟩ = q b² sin(qℓ) + O(h³).

Here sin(qℓ)=r. This is why M has
the same predicted sign without
knowing the grating phase. The
statement is asymptotic. Near a
zero of sin(Ωd), neglected terms
can become decisive.

## What happened in the finite tests?

The [plan](PLAN.md) used three
reference phases, seven delays
and three probe times. Consider
the shortest t=.5 and d=.25,.5.
After multiplying the target sign
by rθ to test the mismatch prediction
as well, the [results](tests.csv)
were as follows.

| Score | Correct predicted signs | Least signed value |
|---|---:|---:|
| D at α=0 | 32/32 | 2.08 × 10⁻⁷ |
| M at all α | 72/96 | −1.04 × 10⁻⁸ |

All 24 misses in M were at r=−1,
d=.5. At d=.25 both scores passed
their respective short tests. At
α=π, D reverses exactly since a
translation by π/q interchanges
the sample points modulo the
grating period. At α=π/3 the large
standing pattern alone can dominate
D. The M values agreed over all
three phases to table precision.

Here are the counts of correct s
for matched training, pooling both
fresh amplitudes and all phases and
delays. There were no abstentions.

| Test time | D | M |
|---:|---:|---:|
| .5 | 84/168 | 132/168 |
| 1 | 84/168 | 48/168 |
| 2 | 84/168 | 24/168 |
| Total | 252/504 | 204/504 |

These are deterministic grid counts.
The mismatch totals were 252 and 300
out of 504. Even at α=0 the D
advantage was limited to 100/168
on the matched grid. A changed
amplitude can retain the short-time
effect. Robust learning on an
unfamiliar family has not been
established.

### Controls

The [controls](controls.csv) include
32 trials per condition.

* Without exposure, after resetting
  C, or with the reference omitted,
  both scores were undecided in all
  trials. Uniform C stays uniform
  with a single plane wave. This
  deliberately uses an unfamiliar
  source that is unreadable this way
  without added structure.
* With a spatially constant reference
  both scores gave 16/32. For α=0,
  conjugation makes opposite training
  directions identical to C. For
  α=π/3, opposite orientations reflect
  the entire experiment at fixed s.
  Each frozen score changes sign, so
  they still cannot beat chance.
  The broader confounding prediction
  in the plan needs qualification.
  An absolute position reference can
  distinguish the shifted patterns
  when α is fixed and nonzero.
* With fresh coupling blocked M
  always vanished. D gave eight
  correct, eight incorrect and 16
  undecided. A standing offset alone
  can look like a strong reading.

## Why the sign can reverse

This is a post-plan explanation
with a separate test in
[628](../628-transfer/). It shows
an actual reversal mechanism. It
does not quantify the error of the
short-time expansion at t=.5.

Consider h=t²/4 and delays
d=π/Ω−βt for fixed β. Use α=0
by translation invariance. Let
F=cos(qx), ν=h/4. Ignoring only
spatial constants, the free-wave
formula gives

    S = −β t ν F + o(ht),   U₁ = ν F + o(h).

The leading position is small
because the pattern is about to
cross zero. Its velocity is still
present. We need one more term in
the fresh response.

    I_o⁽⁶⁾(0) = −32 J U₁′,
    U_o⁽⁸⁾(0) = 128 J (S U₁′+7 U₁ S′).

To see the first identity, use the
621 recurrence. The extra time
derivative can replace the initial
potential change by its time
derivative −2U₁. In more detail,
odd terms require one initial
velocity factor and a spatial
product derivative to distinguish
the signs. These consume three
orders. A varying potential first
costs two more. At order six the
only possible added order here is
its first time derivative. Terms
with only the order-zero change
would be even by time reversal.
The coefficient is thus that of
621 with n=1. The second identity
then follows from differentiating
the receiver equation and C².
For instance the eighth derivative
of U_o has terms −4S I_o⁽⁶⁾(0)
and −28U₁ I_o⁽⁵⁾(0).

Write c₀=128J/6!. At the read time,

    (U_o)_t = c₀ t⁷ ν (−β+1/7) F′ + o(ht⁷),
    U_o = c₀ t⁸ ν (−β+1/8) F′/7 + o(ht⁸),
    ΔU_e = (1−β)t ν ΔF + o(ht),
    Δ(U_e)_t = ν ΔF + o(h).

The spatially varying remainders
after time expansion gain a factor h
by smooth dependence since at h=0
the observer stays uniform. Therefore

    M/(s c₀ t⁸ ν²) → q sin(qℓ) [β²−β+1/8].

Indeed the factor in brackets is
(−β+1/7)(1−β)−(−β+1/8)/7.
Its sign is negative at β=1/2
and positive at zero and one.
A shift-invariant reading removes
uncertainty in position. It does
not remove the time evolution of
the acquired grating.

### Could we simply keep a conserved quantity?

After release the free energy of C
is independent of s by reflection.
The signed momentum

    P=−⟨C_t C_x⟩,    P_t=g⟨I U_x⟩

is odd in s in this geometry.
For fixed preparation it starts
from zero and the odd response
above gives

    P = −32 s J t⁶ ⟨(S′)²⟩/6! + O(t⁷).

Its short-time sign usually reads
−sθ, which still depends on θ. This motivates
changing the calibration pulse to
give C a direction of motion in 628.

## Physical and computational costs

Use mean free energies

    E_C=⟨(C_t²+C_x²)/2+(U−1)²/4⟩,
    E_v=⟨(|v_t|²+|v_x|²)/2+4(I−1/16)²⟩.

During contact the additional energy
is ⟨U I⟩. The wave equations give
constant total energy between
switches. Switching on supplies
that interaction energy. Switching
off extracts its current value.
Spatially uniform switches give
no momentum impulse. During contact
the two momenta change by opposite
amounts by integration by parts.
The source momentum uses the real
dot product on complex components.

For example, calibration cost .07733
in source energy. Switching supplied
.078125 then removed about .07268.
The departing source carried .08253
and C retained about .000238.
Matched probes brought .06375 or
.13104. Their final RMS intensity
change from A² ranged from .000069
to .00576. The observer does disturb
the source. Each sampled test time
counts as an alternative release,
with its own work and discarded
source. Resetting to the blank
removes the stored energy in that
control. None of this counts the
hardware to synchronize pulses,
prepare the reference, handle
discarded waves or implement the
measurement.

The [table layout](PLAN.md) includes
this energy ledger, the intensity
change and the final P. Velocities
and the full periodic fields are
evolved. The two-site comparison
does not reconstruct the wave. The
array score requires sampling the
spatial average and rate accurately
enough to resolve tiny differences.
A reported gap in a calculated score
does not itself guarantee sensor
accuracy.

## Verification

Use NumPy and run `python3 observer.py`
then `python3 check.py --details`.
The driver uses Fourier spatial
derivatives and RK4. The independent
replay splits three real fields
into kinetic and potential parts,
with centered 12th-order spatial
differences and a sixth-order
symmetric time step.

| Solver | Grid | Steps per unit | Energy error | Momentum error |
|---|---:|---:|---:|---:|
| Fourier | 64 | 128 | <2.9 × 10⁻¹¹ | <2.4 × 10⁻¹² |
| Fourier | 128 | 256 | <1.7 × 10⁻¹² | <7.5 × 10⁻¹⁴ |
| Differences | 72 | 128 | <5.5 × 10⁻¹³ | <3 × 10⁻¹⁶ |
| Differences | 108 | 256 | <3.7 × 10⁻¹⁴ | <2.1 × 10⁻¹⁶ |

These are absolute balance checks
at the monitored stages. Refinement
changed D by less than 10⁻⁹ and
2.3 × 10⁻¹² respectively, M by
less than 3.4 × 10⁻¹³ and
2.1 × 10⁻¹⁵. Fine comparisons
against the tables gave differences
below 6.7 × 10⁻¹¹ for D and
5 × 10⁻¹³ for M. All fine decisions
agreed on 1008 tests and 160 controls.
The finite trials are numerical.
The conjugation obstruction and
small-contact limits are analytical.
