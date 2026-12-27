# 643 · Delay first or attenuate first?

**Order matters.** A splitter
applied just *before* the third
contact gave 27/27 correct answers
on the shortest clean grid. Put
the same splitter just *after*
the second contact, then wait,
and the reader always reported
decrease. Both versions used the
same two initial signals. Neither
read any state to set the gain or
timing. The splitter and clocks
were supplied externally.

## The difference between making a copy and scaling

Keep [639](../639-copy/)'s
uniform equations and decisions.
The proposed reference was a new
launch. The second signal begins
at intensity q=.01Y, with complex
amplitude b and velocity
b′=i√(1+16q)b. A new launch at
intensity gq rotates initially
at √(1+16gq). Scaling both b
and b′ by √g preserves the
original angular speed.

For example Y=8 and g=1/32 give
initial angular speeds √1.04 and
√2.28. During contact the equation
for I=|b|² gives

    I″=2|b′|²+2(1−2C²−16I)I.

Thus the scaled duplicate has a
larger initial I″ by 32g(1−g)q².
The difference in I grows as
16g(1−g)q²t² to leading order.
It enters C′ through integration
and the score divides by h. This
predicts order h² or smaller in
the normalized score. For the
maximum q=.12 the leading effect
in the direction of the final kick
has magnitude

    16g(1−g)q²h²/(3δ) = .2325 h².

Both start with I′=0. Holding
the scaled second **outgoing**
state instead also preserves the
limiting score since it converges
to the scaled initial state as
h→0. A frozen hold needs storage.

## The numerical challenge

The [plan](PLAN.md) specified these
seven sources for the third contact.
All start intervals are π/√2 in
the [clean grid](tests.csv).
For each of nine Y values we
used all three labels. Here are
the correct counts out of 27.

| Source, gain 1/32 unless stated | 1/512 | 1/256 | 1/128 | 1/64 | 1/16 | 1/8 | 1/4 | 1/2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 New launch | 27 | 27 | 27 | 27 | 27 | 25 | 21 | 16 |
| 1 Scale duplicate initial state | 27 | 27 | 27 | 27 | 27 | 25 | 21 | 17 |
| 2 Scale outgoing, hold frozen | 27 | 27 | 27 | 27 | 27 | 25 | 21 | 17 |
| 3 Free flight then split | 27 | 27 | 27 | 27 | 26 | 24 | 21 | 16 |
| 4 Split then free flight | 9 | 9 | 9 | 9 | 9 | 9 | 9 | 9 |
| 5 As 3 with 1/64 | 27 | 27 | 27 | 27 | 27 | 26 | 20 | 16 |
| 6 As 3 with 1/48 | 27 | 27 | 27 | 27 | 27 | 25 | 21 | 16 |

For modes 0 and 1, maximum clean
|ΔR|/h² over the first four
durations was .23250, .23248,
.23243, .23221 respectively.
Absolute differences rose from
8.87×10⁻⁷ to 5.67×10⁻⁵ across
those durations. By h=1/2 they
reached .03323. The modes gave
different decisions once. With
Y=8 and s=1, R was 1.01001 on
the new launch, .99488 on the
duplicate and .99270 on the
held outgoing wave.

## Why a late splitter is safer

Let the second outgoing source
evolve freely under

    b″=(1−16|b|²)b.

It no longer feels the restoring
term −2C²b. Scaling immediately
can leave the source close to the
unstable equilibrium b=0. With
I<1/16 both terms in free I″
push intensity upwards. During
the scheduled gap the small
signal can grow very large.
At h=1/512 on the clean grid,
mode 4 gave third input levels
I/δ between 5.42 and 12.60,
compared with .217 to .481 in
mode 3. In every mode 4 trial
including the controls R>1.68.

For a late splitter the short
limit gives a uniform guarantee
over even the worst source phase.
The limiting free launch starts
with I=q and I′=0. Energy and
angular momentum obey

    H=|b′|²/2+4(I−1/16)²=1/64+12q²,
    L²=(Im(conj(b)b′))²=q²(1+16q).

Since I|b′|²=L²+(I′/2)² we get

    −I′²/8 = L²/2+4I(I−1/16)²−HI
            = (I−q)[4I²+(4q−1/2)I−8q²−q/2].

The quadratic has a negative
root and a positive one above q.
Thus I lies between q and

    Q(q)=(.5−4q+√(144q²+4q+.25))/8.

Both endpoints occur. I″ starts
positive and the travel time to
the next simple root is finite
since the inverse square root is
integrable there. Q increases over
q∈[.04,.12] by differentiation.
Hence **every** source phase gives
a reference level in

    [4g,100g Q(.12)],   Q(.12)≈.21179943.

With exact observer timing, 639
gives the limiting score |Z−s|.
We need 0<Z<.5, so gains 1/64
and 1/48 work even for arbitrary
free-flight source phases. Their
largest levels are .33094 and
.44125. At 1/32 the largest level
is .66187, enough to break the
rule. The best worst score margin
over those phases would balance
4g and .5−100g Q(.12), giving
g≈.019857. This last value is
derived after testing and was
not used to set the gains.

This phase envelope deliberately
allows more variation than the
actual clean schedule. In that
schedule the source and receiver
wait the same time. The 1/32
split passed the shortest clean
grid. With v=+.4, u=0, h=1/512
and Y=10.25 it already failed for
s=0. The incoming level .52990
gave R=.53346. The following
counts combine the six prespecified
[clock disturbances](controls.csv),
giving 162 cases per cell.

| Mode | 1/512 | 1/64 | 1/8 |
|---|---:|---:|---:|
| 0, 1 or 2 | 155 | 154 | 145 |
| 3 | 147 | 148 | 145 |
| 4 | 54 | 54 | 54 |
| 5 | 160 | 159 | 143 |
| 6 | 157 | 157 | 145 |

These are deterministic counts
with shared trajectories. The
weaker gains also failed on
some disturbed trials.

## Accounting for the apparatus

The split is an imposed orthogonal
rotation on two equal source
coordinates and their velocities.
Feed it the signal and an auxiliary
source at zero with zero velocity.
The two outputs have amplitudes
and velocities scaled by √g and
√(1−g). The kinetic energies add
to the original one. The angular
momenta add as well. The potentials
are quartic, so the signed work
of this idealized map is

    H(kept)+H(discarded)−H(input)−H(empty)
    = −8g(1−g)I².

This operation must remove energy.
An empty port carries H=1/64 in
this convention. It is an unstable
initial condition. The code never
assumes that a physical splitter
can implement this map by free
evolution. In particular it does
not model a mechanism to hold
the auxiliary field exactly at
zero, dissipate energy, freeze a
wave, trigger contacts or route
the signal. [641](../641-echoes/)
investigates a different physical
implementation.

For example X=Y=8, h=1/512 and
perfect timing give these third
source accounts. Extra is supplied
energy beyond the first two launches.
Discard is the unused split output.

| Mode | Extra | Split work | Discard | Incoming | Switch on | Switch off |
|---|---:|---:|---:|---:|---:|---:|
| 0 | .015700 | 0 | 0 | .015700 | .002500 | −.002500 |
| 1 | .108050 | −.001550 | .089250 | .017250 | .002500 | −.002500 |
| 2 | .015625 | −.001550 | .089250 | .017250 | .002500 | −.002500 |
| 3 | .015625 | −.001552 | .089249 | .017249 | .002502 | −.002502 |
| 4 | .015625 | −.001550 | .089250 | .017250 | .098972 | −.099160 |

Mode 1 adds a duplicate of the
original signal. Modes 2 through
6 reuse the second outgoing source.
Modes 2 and 4 start with the same
split. Free motion preserves energy
but changes intensity, so switching
work can differ greatly.

## Verification

Run `python3 attenuation.py` then
`python3 check.py --details` with
standard Python and 632 alongside.
The driver extends 632's direct
complex RK4 method to arbitrary
incoming states at rates 384 and
768. The independent replay evolves
I,I′,|b′|² by Taylor series at
rates 8 and 16. It splits those
three variables in proportion to
g and computes the work from
the actual energies.

All 4,914 decisions agreed.
Maximum absolute refinement was
below 3×10⁻¹⁰, cross-solver error
below 1.8×10⁻¹⁰, energy residual
below 1.4×10⁻¹² and angular errors
below 8×10⁻¹⁵. The closest score
was more than .000748 from a
threshold. Using rounded observer
energies changed no decisions.
The finite trials are numerical.
The phase envelope is a proof
about the ideal limiting model.
