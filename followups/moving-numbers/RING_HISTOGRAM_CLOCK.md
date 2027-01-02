# The runs with three lights left can calibrate the clock

Experimental · [Binary ambiguity](RING_CLOCK_LAWS.md) · [Verifier](ring_histogram_clock.py) · [Control](ring_untouched_check.py)

Keep the unit-rate 32-site experiment at positions 0, 4, 16. Let the actual observation time be unknown, anywhere within one time unit of 8, 16 or 32. Fix one window for the experiment. Each time is chosen independently of the current trajectory, but may vary between trials and between labels. Now record **all three weights**, counting the trials with no reaction.

The event of still having three lights is blind to I versus A at any fixed time. Its probability Z decreases as time passes. For a fixed unknown time, it is an exact clock in the distribution. Every positive time interval has positive probability of containing the first contact, by choosing a finite sequence of hops and a contact in that interval. For mixtures of times we can work directly with a single score.

Score weight one as 1, two as 0 and three as c. Average over independent preparations. Use the exact midpoint from the verifier for the threshold. Values below are rounded.

| Window | c | Mean threshold | Label above | Sufficient launches for 1% errors |
| --- | ---: | ---: | --- | ---: |
| 7–9 | 0.13 | 0.10410536 | I | 44,469,362 |
| 15–17 | 0.25 | 0.18166722 | A | 1,955,689 |
| 31–33 | 0.73 | 0.35488149 | A | 69,881 |

These settings are selected certificates. At a later time a [different placement](RING_INDEPENDENT_CLOCK.md) also saves considerable material.

## Why the control helps

The expected score is P(weight one)+cZ. In each cell of a mesh with spacing 1/60, the first probability increases and the second decreases. Bound each by its more adverse endpoint, even when those endpoints differ. The resulting upper bound for the lower-scoring label is strictly below the lower bound for the higher-scoring label. Call the separation g. These inequalities carry over to any mixture chosen without seeing the current trajectory.

Use the [absolute recursion](RING_CLOCK_LAWS.md) for weight one. For weight three, kill the process at its first reaction. The Poisson recursion starts at the floor of each rational mean, with every outward multiplier at most one. As in the [integer version](RING_SERIAL.md), charge one rounding unit per step and bound the last geometric tail. The control also checks the first-event calculation on a labelled six-site ring.

The score lies in [0,1]. Hoeffding's inequality at margin g/2 bounds each error by exp(−Ng²/2). Take N at least 9.212/g². The same bound follows by conditioning one step at a time for a sequence of fresh trials with conditional means on the correct side. The calculation requires no storage of order or exact time. It does require the independence condition for the current path.
