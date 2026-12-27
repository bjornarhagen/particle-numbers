# 644 · What did three examples teach the observer?

**Three noisy examples improve
the fixed reader from 1/3 to 5/6
correct. Ordinary averaging predicts
every decision at nominal timing.**
Repeating one example gives no gain.
Five independent examples actually
lower accuracy to 3/4. Changing
only the reader lets a single
example match three.

The instrument estimates a hidden
level from past inputs and uses it
on a fresh one. This passes a narrow
test of improvement from experience.
We supplied the averaging weights,
the clock and the decision rule.
No rule had to be acquired.

## One trial

Measure intensity in steps of δ=.01.
The hidden baseline μ stays fixed
within a trial. Each example is
one step high or low, independently.
A fresh, noiseless test Y equals
μ+s with s=−1,0,1. Predict s.

    state = at rest
    for each noisy example:
        interact for h/n
        wait for the next scheduled start
    interact with the fresh test for h
    D = -velocity / (2 h δ)
    return +1 if D > .5, -1 if D < -.5, else 0

Each contact uses a fresh rotating
source as in [632](../632-contrast/).
The spatially uniform receiver
retains position and velocity.
Only this state carries over.
With T=π/√2, example starts are
2T apart. Start Y exactly T after
the last example starts. These
times are external. There is no
readout before Y. The reader gets
h and δ and the released velocity.

We construct the trials in reverse
to keep Y balanced. Choose each
Y=4.23 through 11.23 in steps of
one and use every s at each Y.
Set μ=Y−s and enumerate all 2ⁿ
noise words q. The examples are
Xᵢ=μ+qᵢ. Thus Y by itself gives
at most 1/3 correct. A single
Xᵢ can leak information at the
edges. Of 48 equally weighted
(Y,s,qᵢ) cases, grouping by Xᵢ
and choosing the most frequent
label gives 20/48. Eight central
values have maximum label count
two and four edge values have
maximum one. The interior subset
μ=5.23,…,10.23 balances each μ
and all its histories across the
labels, at the cost of some Y
leakage on that subset alone.

## Tests and controls

The [plan](PLAN.md) fixed h=1/32
and 1/8. All [nominal](tests.csv)
decisions with the original cuts
agree at both durations
for arithmetic, the rectangular
force in [638](../638-oscillator/)
and the two-way waves. All remain
unchanged with score errors up to
.05. The nominal counts per duration
are

| Examples | Correct | Interior μ correct | Largest wave error vs arithmetic |
| ---: | ---: | ---: | ---: |
| 1 | 16/48 | 12/36 | .0401 |
| 3 | 160/192 | 120/144 | .0284 |
| 5 | 576/768 | 432/576 | .0383 |

The errors are upper bounds rounded
up over both durations. The
[controls](controls.csv) use n=3.

| Intervention | Wave at 1/32 | Wave at 1/8 | Linear at 1/32 | Linear at 1/8 |
| --- | ---: | ---: | ---: | ---: |
| Repeat first example | 64/192 | 64/192 | 64/192 | 64/192 |
| Reset before Y | 64/192 | 64/192 | 64/192 | 64/192 |
| Pool all replacement histories | 192/576 | 192/576 | 192/576 | 192/576 |
| Shorten 2T by .1 | 160/192 | 160/192 | 160/192 | 160/192 |
| Lengthen 2T by .1 | 135/192 | 114/192 | 133/192 | 115/192 |

Replacement crosses every μ allowed
at that Y with every label while
keeping q. These counts include
identical physical histories scored
against different answers. They
are exact controls. The gain of
.50 over each history control
exceeded the planned .25. The
positive timing error changed 25
and 46 wave decisions respectively.
Shortening left the counts intact
but reduced the shorter pulse's
.05-robust hits to 147/192. Every
planned prediction passed at h=1/32
and held at 1/8.

## Why three beat five

In the linear model put Ω=√2.
At release a pulse of width b
started t time units earlier
contributes its level times

    (b/h) sinc(Ωb/2) cos(Ω(t−b/2))

to D by integrating the rotating
velocity response, with sinc(u)=
sin(u)/u. Use b=t=h for Y.
For the examples use b=h/n and
t=h+T+kP where P is the spacing
and k counts examples after this
one. At P=2T their weights agree
and tend to −1/n. A spacing error
enters the cosine as k(P−2T) plus
the existing h−b/2 offset, explaining
the asymmetry in the timing test.

The full wave has the same limit
for fixed n. Each short contact
adds −2δ times level times width
to velocity at first order. Over
bounded gaps the displacement is
O(h) and nonlinear restoring terms
are O(h²). Linear free rotation
therefore suffices at first order.
The result after normalization is

    D → Y − mean(Xᵢ) = s − mean(qᵢ).

For noise mean inside ±.5 all
three labels are correct. Outside,
only one of the three is correct.
With odd n there are no ties.
The fractions outside are 2/2,
2/8 and 12/32. With five draws
even a 4-to-1 split gives .6
in magnitude. A 2-to-1 split
with three gives only 1/3. The
mean squared error of the estimate
still decreases as 1/n. The drop
is specific to the discrete noise
and our chosen scoring rule.

### The knowledge inside the reader

For one example, D near ±1 implies
s=0. Near ±2 the sign gives s.
Near zero either change is possible.
The planned reader with this extra
knowledge got **40/48** at each
duration. That matches three examples
with the original reader.

**After seeing the results** we
extended the argument. For odd n
and exact arithmetic D, the integer
nD=ns−Σqᵢ is odd precisely for
s=0. Otherwise its sign gives s
unless nD=0. At zero, every Xᵢ=Y
and both s=1 with all qᵢ=1 and
s=−1 with all qᵢ=−1 give identical
inputs. Even an ideal reader with
all inputs must miss one case per
Y. The odd/even rule attains that
bound, 1−1/(3·2ⁿ), or 5/6, 23/24
and 95/96. For these nominal wave
trials the largest D error is
below .041. Even adding .05 stays
below 1/(2n), enough to round nD
correctly. This is an inference
from stored scores. The rule uses
the exact two-point noise law.
[647](../647-decoder/) challenges it
on fresh launches and a new law.

## Costs and checks

Elapsed time through release is
(2n−1)T+h. At h=1/32 this is
about 2.25, 11.14 and 20.02 time
units even though total contact
time stays 2h. Including the test,
mean launch energies were .18926,
.38051 and .57177. Mean switch-on
work was .15458, .30920 and .46380.
Switch-off recovers almost all of
that work in the ideal ledger.
Departing sources also carry energy
away. These figures exclude hardware
for timing and recovery. Reset
removes stored energy. For a .05
score budget the velocity tolerance
is .001h. Each pulse requires its
own preparation. Arithmetic can
instead accumulate one sum given
exact input levels and n.

Run `python run.py 644` and
`python -B experiments/644-examples/check.py --details`.
The [driver](examples.py) uses a
complex linear response and 632's
RK4 at 256 and 512 steps per unit.
The [checker](check.py) uses real
harmonic arcs and 632's invariant
Taylor solver at 8 and 16 in reverse
case order. Both cache repeated
states. Refinement and cross-check
differences were below 1.4 × 10⁻⁹
in D and 9.2 × 10⁻¹³ in energy.
Balance errors stayed below
1.5 × 10⁻¹³. All labels agreed
under refinement and replay.
The [plan](PLAN.md) gives the table
encoding and the exact control grid.
