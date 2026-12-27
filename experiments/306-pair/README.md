# 306 · Three possible counts now, infinitely many half a lap later

Take the launch in [299](../299-transient/). The winding at
each positive multiple of 4π is −1. Between these checks, even
the **set of possible answers** can change. Pick any sufficiently
large integer k.

| Time | Possible windings when defined |
| --- | --- |
| 8πk | −1 |
| 8πk + 8 − 2π | −1, 0, +1 |
| 8πk + 4π | −1 |
| 8πk + 8 + 2π | −1, −2, −3, … |
| 8πk + 8π | −1 |

At the first intermediate time +1 is possible and −2 is
impossible. At the second, the roles reverse. The result
rules out the guess in 299 that any integer might be possible
at every late time off the 2π grid.

## What stays fixed?

Start the damped wave on a ring of length 8π with

    u(0,x) = 1,       u_t(0,x) = i [2 sin(x/4)+sin(x/2)+P_x(x)].

Pick any finite number of low frequencies to keep exactly.
Allow smooth real periodic P with (mean |P|³)^(1/3) below
a small positive ceiling. There is no upper limit on the
energy. Choose the time first, then a sufficiently small
ceiling for that time, at most 2⁻⁴². Each listed answer
can use its own P under **any** such ceiling. We give no
numerical starting k or ceiling for the intermediate times.

One launch does not have to realize a whole sequence of
answers. Every launch eventually keeps −1. A zero can
also leave the winding undefined at either intermediate time,
as in [293](../293-forecast/).

## Why the difference?

Walk once around the ring. Trace the tips of the arrows in
the plane. Only two short pieces can touch the vertical axis.
One normally crosses to the right above zero. The other crosses
to the left below zero. The original curve makes one clockwise turn.

Two incoming pulses can move a tip up and down. The interaction
also changes its horizontal speed. Two signed integrals along
the paths of arrival decide the effect of strong pulses.

* **At the first time** the tip must keep moving right in
  the upper piece and left in the lower piece. It can cross
  the axis only twice. Changing the height of the first
  crossing takes the winding to zero. Changing both gives +1.
* **At the second time** any extra crossing below zero in
  the upper piece must move left. Any extra crossing above
  zero in the lower piece must move right. Both contribute
  clockwise turns. Repeated narrow pulses can add as many
  as we want.
* When the two pulses can drive the tip in opposite
  horizontal directions, either orientation works by 299.

The [proof](PLAN.md) handles arbitrarily tall peaks.
On either incoming path one pulse can persist. The other
sweeps past at speed two. Its integrated effect stays small
even for an irregular collection of spikes. This estimate
makes the exclusions apply to all launches within the bound.

## What did 137 count?

[The table](sectors.csv) reads the saved
[intervals in 299](../299-transient/rays.csv).
For each index l from 1 through 402 use the times
8πk+l/32−2π and 4π later. Our example is l=256.
The intervals bound two integrals J. Their signs are
opposite when the strong pulses act in the same horizontal
direction at the upper crossing.

| Intervals used | Both times allow every integer | First time allows three, second allows all ≤−1 | Reverse order | Unresolved |
| --- | ---: | ---: | ---: | ---: |
| Original points | 232 | 137 | 0 | 33 |
| Even indices only | 116 | 68 | 0 | 17 |
| Odd indices only | 116 | 69 | 0 | 16 |
| Cover nearby angles | 208 | 132 | 0 | 62 |
| Add .1 each way to original points | 186 | 125 | 0 | 91 |

Covering nearby angles costs an extra allowance for the
gap between samples. Each alternating grid then gives
66 pairs with opposite signs. The statements for nearby
angles exclude exact multiples of 2π in time. Touching
zero leaves a sign unresolved. This includes cases where
a better estimate might give an answer.

The 137 was already visible in 299. The new predictions
for both alternating grids and the extra .1 allowance
passed. Changing the spacing or the proof allowance
changes the tally. There is no electromagnetic parameter
in this count and no evidence here for a link to the
fine-structure constant.

## Replay

From the project root use `python run.py 306`. In this
directory run `python check.py --details` to check all
nine rows against the original bounds. The scripts also
check sample slope inequalities, all four choices of
crossing heights and up to six extra clockwise loops
using exact arithmetic. They use the earlier trajectory
in 299 through its saved estimates. The restrictions on
all possible pulses and the existence of the new launches
depend on the proof.
