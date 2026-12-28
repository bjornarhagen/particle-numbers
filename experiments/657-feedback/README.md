# 657 · Removing the immediate inverse

**A later read retained a gain on
the paired histories. Simply leaving
the original read in place erased
the gain.** The reason is specific.
The original read changes the very
velocity the pointer will store.

[654](../654-pointer/) used a
read impulse, sampled a velocity
and undid the impulse before any
elapsed time. The project
suggested a different schedule.
Write the pointer first and read
the receiver later. Does keeping
the reaction change a later answer?

**After the tests we also found a
population guarantee.** With a
fixed hidden law, equally likely
A or B, the delayed read succeeds
at least 58.591% of the time on
the next answer after 128 pairs,
even with .01 final score error.
That clears the 58⅓% ceiling for
the current pair alone. The
conditions and proof follow below.

## Three schedules

Use 654's constants, S=δh=1/6400,
Ω=√2, P=2π/Ω, a=.95,
λ=−log(a)/P. Each pair has its
own receiver C, with comparisons
released P apart. The pointer M
continues from pair to pair. Use
the same write potential throughout,

    W=(1−C)/(ΩS)
    U_write=Ω(1−a)a^(−3/4) M cos(πW).

Each impulse changes both velocities
by minus the corresponding derivatives
of its potential. The positions stay
fixed at the instant of the kick.

| Mode | At release | At P/4 | At P/2 |
|---|---|---|---|
| 0 | Read, then invert | Write | — |
| 1 | Read | Write | — |
| 2 | — | Write | Read |

In 0 and 1 the read uses
2S(C−1)(7/16+M/2) and the score
is −C′/(2S) after the read kick.
In 2 use

    U_read=−2S(C−1)(7/16−√a M/2).

Read **+C′/(2S)** after this
impulse. The free velocity has
approximately reversed over the
half period. Keep the same cuts
±.5 and count ties as misses.

All times and both couplings are
fixed in the apparatus. The read
still assumes a passive sample
of velocity after an ideal impulse.
No outcome controls a kick.

## The reaction that survives

For mode 2 define the post-read
state by

    r=−√a M,    b=M′+λM.

Take r=b=0 before any pair. Between
events (M,b/Ω) rotates clockwise
at Ω with exponential damping λ.
From a read to the next write
there are 3P/4 units of free time.
At that write,

    M_w=−a^(3/4) b/Ω
    b_w=−Ω a^(1/4) r.

The write changes pointer velocity
by −Ω(1−a)a^(−3/4) cos(πW) and
receiver velocity by

    ΔC′=π(1−a)b sin(πW)/(ΩS).

After a further P/4 the pointer
has M=−[a r+(1−a)cos(πW)]/√a and
b before the read equals a times
the previous b. The read itself
adds −S√a(C_read−1) to pointer
velocity. Thus the exact map is

    r_new=a r+(1−a)cos(πW)
    b_new=a b−S√a(C_read−1)
    score=C′_before_read/(2S)+7/16+r_new/2.

Removing only the read's effect on
M therefore leaves r unchanged at
every read. This uses the absence
of an earlier pointer interaction
with this fresh C, so W is already
fixed before its write impulse.
The effect on b survives. It can
change the next C through ΔC′.

The arithmetic comparison in mode
2 must include the current d in
the parity average before scoring.
In the ideal arithmetic d=−1
switches to zero for prior
r>(.125+.05)/.95. For d=0 the
switch to +1 uses the lower
r>(.125−.05)/.95. At equality
the score is a tie. The same
shift can therefore produce a
different policy when we move
the read.

## After-plan deduction about mode 1

Simply skipping the inverse creates
a different feedback loop. At a
release let m=M and σ=7/16+m/2.
The first read shifts the score
from D to D+σ. It also shifts
the velocity that determines W.
The two rotations still give

    m_new=.95m+.05 cos(πW).

This follows because a read kick
on M′ has zero projection onto M
one period later. The write kick
on M′ depends on W alone. The
write kick on C comes after W has
been determined.

In the ideal arithmetic W=d+σ,
so the update uses

    cos(πW)=(−1)^d sin(π(1/16−m/2)).

For −1≤m≤1/8 the sine is nonnegative.
The largest next m at each m is
therefore bounded by

    F(m)=.95m+.05 sin(π(1/16−m/2)).

The derivative is at least .95−.025π,
so the maximum is F(1/8)=.11875.
The lower bound −1 is automatic.
Starting at zero, **the motion never
reaches the switching threshold**.
This argument holds for every
sequence of integer differences.

### Finite-width proof on the launch grid

For the 56 launch pairs at h=1/64,
[654's data](../654-pointer/tests.csv)
give |D−d|<.000651 and √(2E)<.001
before reading. A further deduction
after [659](../659-enclosure/)
proves both inequalities. That
study encloses D before any read.
Its W bound does not apply to
mode 1. To bound energy, use
only the part through release.

Define V=C′+i(C²−1)/Ω. By
[646](../646-phase/), V rotates
at rate ΩC with real forcing
−2CI, where I is the linked source
intensity. The step boxes in 659
give .75≤C≤1.25 and |I′|≤.5
throughout each contact. Hence
I≤.1431+.5h<.151 on the first
and I≤.1131+.5h<.121 on the
second, with zero drive between.
Starting from rest,

    |V| ≤ 2·1.25·(.151+.121)h,
    |C−1| ≤ Ω|V|/(1+C) < .009.

Repeat with 1.25 replaced by 1.009
and C≥.991 to get |C−1|<.0062.
The angle remaining until release
for any part of the first pulse
differs from π by at most
Ω[h+.0062(T+h)]<.042. For the
second it is at most Ω·1.0062h
< .0223. Taking the imaginary
part of the rotating integral at
release gives

    |Im V| ≤ 2·1.0062h(.151·.042+.121·.0223) < .00029.

The certified D bound gives
|C′|≤2S(3+.000651)<.000938.
Thus √(2E)=|V|<.001.

Immediately after reading write
y=Im V. The impulse changes only
the real part by −2Sσ, so |y|<.001
and |V|<.0013. As in [646](../646-phase/),
free flight rotates V with angular
speed ΩC. It keeps |V| fixed, hence
|C−1|<.001 on the branch near one.
The angle θ after P/4 satisfies
|θ−π/2|<.0016. At the write,

    W=[2(D+σ)sin θ−(y/S)cos θ]/(1+C).

Use |D+σ|<3.94, |y/S|<6.4. Then

    |W−d−σ| ≤ .000651
        + [3.94(.001+.0016²)+6.4·.0016]/1.999
        < .008.

Thus m_new≤.11875+.05π·.008<.121.
Even adding .000651 to the maximum
read shift gives less than .5. Its
minimum minus .000651 stays above
−.5. Every decision agrees with
sign(d). The feedback acts on the
pointer, but never crosses a cut.

## After-plan population bound for mode 2

Take the same 56 input pairs at
h=1/64 and exact scheduled impulses
of mode 2. Allow an additive error
of up to .01 on the **final score
only**. That observation is passive.
The mechanism uses the actual
momenta and exact write force. We
make no error allowance on the time,
coupling strength, initial receiver
state or pointer dynamics.

### Control the second pointer coordinate

The actual apparatus starts with
r=b=0. We allow the more general
case |r|≤1, |b|≤3·10⁻⁶ at the
preceding read phase. Both bounds
will persist. A bound on position
alone would not control the feedback
through b. For a blank start one
can take the preceding state to be
zero and continue the pointer freely
until the first write.

Because mode 2 does nothing to C
before the write, [659](../659-enclosure/)
now also bounds W. Its immediate
inverse leaves the same free C
trajectory we use here up to the
instant of writing. The bound
|W−d|<.001028 implies

    |ΔC′| ≤ π²(1−a)·.001028 |b|/(ΩS) ≤ 2.3 |b|.

Thus the kick magnitude is at most
6.9·10⁻⁶. The release bound |V|<.001
proved above gives |V|<.001007
through the instant before reading.
Since Ω·.001007 < 1−(1−.00072)²,
we have |C−1|<.00072. Therefore

    |b_new| ≤ .95·3·10⁻⁶ + S·.00072 < 3·10⁻⁶.

The bound on r persists directly
by convexity of its update. Both
estimates hold for arbitrary
sequences on the launch grid.

### Bound the raw score before adding the shift

The rotation of V from release
to read differs from π by at
most .00072π<.00227. The rotation
from write to read differs from
π/2 by less than .00114. The
read velocity is the real part of
the rotated release V plus the
write kick rotated through the
last quarter. These rotations use
the actual C along the trajectory.
The kick therefore contributes at
most 6.9·10⁻⁶·.00114 in absolute
velocity. Using the two release
component bounds above gives

    |C′_before_read/(2S)−d|
      ≤ .000651 + [.000938·.00227²/2
        + .00029·.00227 + 6.9·10⁻⁶·.00114]/(2S)
      < .003.

### Reuse a conservative population calculation

Now take the fixed-law model of
[655](../655-window/). Choose A
or B once with equal probability,
then draw pairs independently
given that law. Use the last 128
pairs before the fresh comparison.
Let r be the post-read value after
the last of those earlier pairs.
It is the input to the current
update. The true r is within

    R(f)=a¹²⁸+(1−a¹²⁸)(10/4000+5f²)

of the auxiliary grid in 655,
with f=.002. This follows from the
same recurrence, since W is within
f of the integer d at every write.

Budget 3 of 655 places its low
and high boundaries at 1/8 plus
or minus R(.040)+.084. This
half-width exceeds R(.002) by

    .084+(1−a¹²⁸)·.00798 > .091.

Therefore a low grid state forces
r<.034, a high state r>.216.
The updated r_new is at most
.95·.034+.05=.0823 in the former
case and at least .95·.216−.05
=.1552 in the latter. Even with
the current d participating in the
update, these lie outside the strip
1/8±2·.013. The .013 allows the
.003 raw error and .01 score error.
Hence the low and high decisions
are exactly those of 655. Inside
its uncertain strip the same lower
reward of 40 per 120 applies. Only
d=−1,0 can ever change answer,
since |r_new|≤1.

This transfers the 655 low, high
and uncertain reward bounds to
mode 2. Its [fixed-law row](../655-window/tests.csv)
at n=128, budget 3, proves a
success probability of at least
58.591% on the next pair. The
same statement holds after more
pairs by considering only the last
128, because the initial bounds
on r and b persist. It concerns
the specified population, with
no guarantee on an individual
regime or path. This reuses the
grid categories for the shorter
h=1/64. It does not assert that
the delayed mechanism works at
h=1/8.

## Observations and costs

Use [654](../654-pointer/)'s first
paired seed without switching. Each
of two paths has 512 observations.
At each step keep that path's past,
regime and current Y. Count all fresh
labels and noise values with their
true weights. Only the sampled input
updates the state. Each combined
denominator is 122,880. This single
pair of streams cannot establish a
population accuracy.

| Mode | Wave | With ±.01 error | Disagrees with arithmetic |
|---|---:|---:|---:|
| 0 Original with inverse | 78,700 | 77,112 | 122 |
| 1 Omit inverse | 71,680 | 71,680 | 22,835 |
| 2 Later read | 78,340 | 76,792 | 99 |
| 3 Write ±.001 | 78,360 | 76,832 | 329 |
| 4 Read ±.001 | 78,340 | 76,808 | 99 |
| 5 Write ±.01 | 72,797 | 71,629 | 17,674 |
| 6 Suppress read reaction | 78,340 | 76,792 | 99 |

The baseline is 71,680 or 58.33%.
Mode 2 got 63.75% versus 63.78%
for the updated parity calculation.
The pre-update parity comparison
for modes 0 and 1 gave 64.08%.
The error column changes the
observed score only. In modes 3–5
the indicated timing error alternates
positive then negative. The larger
write error nearly removed the gain
and left it below baseline with
the .01 score error.

Mode 6 is a deliberately broken
interaction. Suppressing only the
read kick on M left sampled M
unchanged up to roundoff. The
maximum measured score difference
was about 1.21·10⁻⁷ and none
of the aggregate accuracy counts
changed. This test gives evidence
of a small reaction but no evidence
that the gain needs this reaction.

The largest absolute write kick on
C over the sampled paths rose from
4.35·10⁻⁸ in mode 2 to .00252
and .0335 with alternating write
errors .001 and .01. The timing
matters even when the number of
hits hardly changes. See the
[energy accounts](controls.csv) and
[sampled states](tests.csv).

The [plan](PLAN.md) defines the
columns. Each impulse costs the
change in the two kinetic energies.
Pointer heat is the drop in its
kinetic plus quadratic potential
energy during free flight. Across
both mode 2 paths, net write work
was about 5.5454, net read work
6.60·10⁻⁶, heat 5.5280 and final
pointer energy .01735. The
receiver account begins with its
energy at release. It ends with
its discarded energy. Preparation
and switches leading to release are
the same as in 654.

There is another cost. The next
pair starts at P/2−h after this
release. Its first contact therefore
overlaps the wait for the delayed
read. We need two isolated receiver
channels or an altered schedule.
Only the common pointer couples
between pairs in this calculation.
No real actuator, sensor or reset
hardware is included.

## Numerical failure and independent checks

Our first [driver](feedback.py) run
failed its predeclared tolerance.
Using 632's Cartesian RK4 at 256
and 512 steps per unit time, the
maximum unshifted score difference
was 6.9921·10⁻⁶. The limit was
10⁻⁶. This happened with an
alternating .01 write error on
step 344 of the A path at
Y=11.31, d=−3. Both balance errors
were below 5.6·10⁻¹⁵.

The write kick on C contains a
factor 1/S and its sine has an
argument proportional to 1/S.
Consequently the derivative of
the kick with respect to position
can grow as |M|/S². A write off
the zero crossing can magnify a
small error in the arriving C.
We refined both input preparations
and the shared incoming free flights
to rates 1024 and 2048, centering
the free position on C−1. We kept
the original rates after the first
unreversed kick. The design and
tolerances stayed fixed.

The [checker](check.py) uses 632
intensity Taylor launches at rates
8 and 16. It solves free receiver
motion after release by integrating
around the energy circle. For
initial V and positive C, rotating
through angle α takes time

    t = (1/Ω) ∫₀ᵅ [1+Ω Im(V exp(iu))]^(−1/2) du.

It inverts this relation with
Newton steps and 8 or 12 point
Gauss–Legendre quadrature. It
superposes damped complex rotations
from each pointer kick and verifies
the exact sampled recurrence in
modes 2 and 6.

The revised refinement changes
were below 2.07·10⁻⁸ in the
driver and 1.29·10⁻⁸ in the
checker on trial quantities,
below 4.79·10⁻¹¹ and 2.60·10⁻¹²
on aggregate energy checks.
The replay differed from the
saved values by at most 1.68·10⁻⁹.
Maximum balance residual was below
4.29·10⁻¹⁵. The largest Ω|V| in
the phase inversion was below .062,
keeping C positive. All recorded
answers and counts agreed.
Continuous columns use 10⁻¹² units.

    python run.py 657
    python -B experiments/657-feedback/check.py --details

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-657)
