# 668 · A pointer that changes another pointer's loss

**The mechanism changed how much
of a past input survived. The
simpler fixed memory still predicted
better.** At long dwells the
variable-loss system scored
59.98%, the fixed one 60.35%.
At shorter dwells they scored
58.80% and 59.60%. A precision
test exposed a failure in
which a rounded memory can move
only upward until its control
output saturates.

## What changes physically?

Use a fixed coupling that can send
part of one oscillator's motion
into another. The position of a
third oscillator controls how
much is sent. The project
proposed this mechanism for the
rule tested in [667](../667-switchboard/).
We supplied the couplings, the
function of position, the clocks
and the interpretation of readings.

Here is the map to reproduce.
All assignments after the score
form one update.

    m = u = 0
    v = .040
    for each input pair:
        score = D + 7/16 + m/2
        answer using cuts at −.5 and .5
        x = cos(π W)
        a = retention(v)
        m = a*m + .0125*x
        u = .95*u + .05*x
        v = .998*v + .002*u*u

The intermediate variable u
averages recent parity signs.
The variable v averages the
square of that smoothed signal.
Persistent laws tend to produce
larger sustained excursions in
u, as investigated in
[664](../664-volatility/). A
larger v tends to keep old m
longer. The reader never sees
the actual law or its rate.

For t clipped to [0,1] from
(v−.030)/.020 we use

    retention(v) = .8 + .1875 t²(3−2t).

The retained **amplitude** fraction
ranges from .8 to .9875. The
corresponding retained energy
fractions before the next write
are .64 and .97515625. Changing
the amplitude fraction changes
the time needed to forget an old
input. The new contribution
.0125x is unchanged.

### Mechanical implementation

Take [654](../654-pointer/)'s
fresh receiver C, h=1/64, S=.01h,
Ω=√2 and period P=2π/Ω. Use D
from velocity at release and W
from position a quarter period
later. Three unit-mass oscillators
M,U,V have this same frequency.
At release set their respective
(position, momentum) pairs to

    (m,0), (u,0), (0,Ωv).

An undisturbed quarter turn maps
(z,p) to (p/Ω,−Ωz).

1. Apply the read impulse
   2S(C−1)(7/16+M/2). It changes
   C′ by −2S(7/16+M/2) and the
   M momentum by −S(C−1). Reading
   −C′/(2S) gives the score. Use
   the exact inverse with no time
   elapsed. Both momenta are
   restored. The sensor is passive.
2. After P/4 the M,U positions
   are zero and their momenta
   −Ωm,−Ωu. Now V=v at rest.
   Mix M with a fresh identical
   oscillator R at rest at zero.
   For θ=acos(retention(V)) apply
   the integrated Hamiltonian

       θ(V)(M p_R−R p_M).

   Hamilton's equations rotate
   (M,R) and (p_M,p_R) by θ.
   V stays fixed during the pulse,
   and p_V changes by −θ′(V)
   times the conserved expression
   M p_R−R p_M, zero here. This
   coupling requires momentum as
   well as position. Repeat for
   U with an independent blank
   and cosine .95.
3. At the same instant apply
   Ω(.0125M+.05U) cos(πW).
   This adds −Ω(.0125x,.05x)
   to the two momenta and has zero
   derivative with respect to C
   since M=U=0. Discard C.
4. After another P/4 the U position
   is −u_new and V has state
   (0,−Ωv). Rotate V into a third
   blank with cosine .998, then
   apply .002Ω V U². This adds
   −.002Ω(u_new)² to p_V with
   zero reaction on U since V=0.
   The last half period restores
   all three release phases exactly,
   with the updated m,u,v above.

This proves the map by induction
under ideal pulses and timing.
The [driver](attenuator.py)
uses the harmonic flows, retained
momenta and discarded partners.
The read and inverse enter as
their combined identity on state
and the shifted score. The
[checker](check.py) uses the
scalar map. Neither simulates
finite-duration implementation of
the couplings.

### A direct test of retention

Prepare m=.13, set v to .03 or
.05 and block the new drive for
one write. No measurement controls
the loss. The next release has

| Prepared v | m after free motion and transfer | Next score at D=0 |
|---|---:|---:|
| .03 | .104 | .4895 |
| .05 | .128375 | .5016875 |

Even an actual d=0 pair with
|D|<.000651 must then give
different answers, using the
same cuts. The two M amplitudes
differ before that next read,
including if we omit the next
read entirely. A change to only
the read threshold could imitate
the answers but could not explain
this motion. Changing only the
input gain would have no effect
with input blocked.

In the running test leave the
drive active. At each sampled
update except the last, compare
separate copies with the control
position set to .03 or .05 at
the rotation, leaving the same
old m and same input. The score
difference on **every** next pair
must be .1875m/2. This is a
separate intervention, using
additional preparation and work.
Its outputs never enter the
working histories.

## What the streams showed

Use the [plan](PLAN.md) and
667's first four fresh seeds,
667201 through 667204. Each has
four matched paths of 4,096 steps.
At every step one path has each
combination of the two current
noise laws and rates. The law
can switch with probability .002
or .20. The rate itself switches
with probability j/2048. The
paths share random draws.

At each encountered history and
level Y we integrate over every
fresh true label and noise under
the current law. Only one sampled
pair supplies the next update.
Each column has 65,536 histories
and 7,864,320 weighted tickets.
Each group of four paths forms
one paired seed. The many steps
within it are dependent. The
following [percentages](tests.csv)
summarize these four particular
seeds, without a population claim.

| Mode | Reader or control | j=1, long | j=16, short |
|---:|---|---:|---:|
| 0 | Arithmetic parity | 59.980 | 58.797 |
| 1 | Mechanical | 59.977 | 58.797 |
| 2 | Linear receiver | 59.981 | 58.797 |
| 3 | Fixed .9875 | 60.354 | 59.604 |
| 4 | Fixed .8 | 58.333 | 58.333 |
| 5 | Supply .040 to loss | 58.333 | 58.333 |
| 6 | Reverse cue | 58.340 | 58.428 |
| 7 | Gain 1−a | 59.699 | 59.263 |
| 8 | Fixed .9875, move threshold | 60.035 | 58.816 |
| 9 | Reset m | 58.333 | 58.333 |
| 10 | W offset +.01 | 59.974 | 58.796 |
| 11 | Round v to 1/256 | 58.333 | 58.333 |
| 12 | Round v to 1/4096 | 60.272 | 59.531 |
| 13 | Signed linear write | 58.333 | 58.333 |
| — | Mode 1, worst read error ±.01 | 59.344 | 58.147 |
| — | Mode 1, shuffle past states | 57.315 | 57.761 |

Mode 1 beat resetting m, less
so at short dwells. Its sampled
hit percentages were 59.941 and
58.679. The advantage disappeared
at short dwells under worst-case
final score error .01. A constant
write offset of .01 had much
less effect on these histories.
Mode 8 keeps the fixed memory of
mode 3 but reads m times
.0125/(1−a(v)). This extra read
logic has access to v as well
as m. It narrowly beats mode 1.
These results give no reason to
prefer control of the loss on
prediction accuracy alone.

The linear receiver is an oscillator
about C=1 with acceleration
−2(C−1)−.02L during contact at
level L and zero drive between.
The half-period separation reverses
the first rectangular response.
Integrating the cosine impulse
response then gives
D=d sin(Ωh)/(Ωh). A free quarter
turn gives W=D. This control
keeps all the nonlinear pointer
couplings and timing. It performed
much like the nonlinear receiver.
Mode 13 instead changes the
write x to W/3.01 in the two
pointers. It gave memoryless
decisions here.

Relative to arithmetic, mode 1
disagreed on 0.0299% and 0.0252%
of fresh weight. Mode 2 disagreed
on 0.0027% and 0.0030%. All eight
arithmetic sampled and conditional
totals agree exactly with 667
rule 7 on these seeds.

**After-plan shuffle.** Permute
the four existing pointer states
uniformly for a diagnostic read
only. At a common Y, each state
gets the same two laws equally.
Both programs report the expected
hits under that shuffle. The
four numerators over 3,932,160
per seed are

    j=1   2261970 2266470 2240780 2245640
    j=16  2271130 2287300 2254800 2271820

**[One-step interventions](controls.csv).**
The two forced positions gave
different answers on 1.129% and
1.045% of the fresh weight. The
largest score differences were
.04400 and .03792. Keeping more
motion gave 59.9775% versus
59.7432% at long dwells and
58.8010% versus 58.7036% at
short dwells. The histories
entering both probes are those
of mode 1. Permanently fixing
the retention changes the histories
and gives a different comparison.

## A rounding trap

Round only v after each update,
nearest with ties up. This is an
external operation in the controls.
At 1/256, v first rounds to 10/256.
The next change before rounding
is .002(u_new²−v). Both extremes
of u_new² in [0,1] give magnitude
below half a step. The control
never moves again. Its retention
is less than .89375, so

    |m| ≤ .0125/(1−.89375) < .118.

With the measured D error this
cannot change sign d via the
readout. The same reasoning
covers modes 4 and 5.

**After-plan explanation for the
finer grid.** Mode 12 did better
than the original controller here.
Its controller also gets stuck.
Write v=k/4096 after rounding.
Then the next unrounded value in
grid units is

    .998k + 8.192 u_new².

For k≤250 this cannot fall below
k−.5. At k=250 the limit is
exactly 249.5. Monotonicity of
this lower bound also prevents a
drop below 250 from any higher
k. Thus once k≥205 the output
of the retention function is
.9875 forever since 205/4096>.05.

In this noiseless model it reaches
that range almost surely on an
infinite random stream. The first
update rounds to k=164. For every
even d, |W−d|<.001028 implies
x>.999994. Starting at u≥−1,
30 consecutive evens lift u
above .57 by the geometric sum.
Further evens keep it there.
While k<205 this gives an increment
before rounding above two units,
so 21 more suffice. Each disjoint
block of 51 has conditional chance
at least .4⁵¹ of all evens, even
given the earlier stream. The
chance of avoiding such a block
forever is zero. This crude bound
says little about the time needed
on a particular finite path.
The permanence proof assumes the
specified rounding convention and
no further disturbance of v.

## Work and numerical checks

The pointer energy at release
is m²+u²+v². A rotation retaining
amplitude fraction a sends
(1−a²)m² to the outgoing partner
for M, and similarly for U,V.
Kicks can add or remove kinetic
energy. Summed over the 16 paths
per dwell, each with initial
energy .04², we found

| j | M loss | U loss | V loss | Net write work | Final stored |
|---:|---:|---:|---:|---:|---:|
| 1 | 29.4263 | 300.4440 | .6315 | 332.0785 | 1.6023 |
| 16 | 19.7986 | 287.2763 | .5411 | 309.0502 | 1.4598 |

These cover the three pointers
of mode 1. In addition we need
three blank partners each update,
a fresh receiver and two rotating
sources as priced in 654, the
read and inverse, precision of
the interaction strengths, and
the clock. A fixed external
schedule gates every coupling.
Nothing establishes favorable
energy or speed relative to the
arithmetic recurrence.

### How accurate are the reused waves?

We used the 56 relevant stored
fields in 654 and checked
membership in the intervals from
659. There was no new integration
of the receiver here. Across
these inputs the largest distances
of stored D,W from the interval
centers were 4.9629 and 4.9345
times 10⁻⁸ respectively. The
interval radii are 10⁻⁷. Thus
each stored signal is within
1.5·10⁻⁷ of the true signal.

Here is an after-plan justification
of the .000002 score allowance in
mode 1. The cosine error at inputs
within .001028 of an integer is
bounded by

    e=π²·.001028·1.5·10⁻⁷ < 1.523·10⁻⁹,

using the derivative bound along
the segment. The u error is at
most e by convexity and the v
error at most 2e since |u|≤1.
The maximum slope of retention
is 14.0625. Both trajectories
have |m|≤1. Starting with zero
error, that bounds the m error by

    (14.0625·2e + .0125e)/.0125 = 2251e.

Hence the score error from the
input table is at most
1.5·10⁻⁷+2251e/2 < .000002.
Allowing this amount removes
only 16 and 46 correct tickets
respectively from mode 1. This
bound concerns the exact map
with perturbed inputs. The counts
still rely on numerical evaluation
of that map.

### First failure and replay

The first run triggered the
10⁻¹² diagnostic at j=1,
seed 667202 with distance
6.5141·10⁻¹³. We kept the
threshold and added decimal
replay of every flagged history
from the original table integers
at 52 and 80 digits. All three
flags concern mode 12 at the
same half-step 249.5/4096.
Step indices start at zero.

| j | Seed | Initial rate, law | Step | Refined value minus half-step |
|---:|---:|---|---:|---:|
| 1 | 667202 | Slow, B | 1990 | 6.5141052·10⁻¹³ |
| 16 | 667202 | Fast, B | 3481 | 1.2441839·10⁻¹³ |
| 16 | 667204 | Slow, A | 1276 | 1.5212648·10⁻¹³ |

Each difference stayed positive
with agreement below 10⁻⁴⁶
between the decimal calculations.
At k=250 the positive offset is
.002 u_new². This explains why
the near ties clustered at that
boundary. No decision or count
needed a change.

Run `python run.py 668` then
`python -B experiments/668-attenuator/check.py --details`.
The checker draws bounded random
integers from raw random bits.
It uses a separate count of the
fresh votes. Only d=−1 and 0 can
move across a cut because all
read parameters have magnitude
at most one and the D error is
below .000651. Other correct
votes total 40 of 120 under
either law and stay well outside
the safety margins. Their distances
also exceed the first query's
minimum, so only the moving cuts
matter to the minimum over all
queries.

All 112 tests and eight grouped
controls agreed on counts. Maximum
disagreements in margins and probe
peaks were below 5·10⁻¹³, and in
energy below 9·10⁻¹³. Energy
residuals were below 9·10⁻¹³ in
the driver. The high precision
reruns check numerical decisions
on stored input data. They do not
certify a physical rounding device.

[Topic guide](../../FORGETTING.md) · [Sources and methods](../../SOURCES.md#study-668)
