# 276 · A whole range of turns fits the same readings

**At 13 sites, one pair of intensity lists can describe 64 states
with six different turn counts.** The same counts persist if you
perturb every reading slightly while keeping the two totals equal.
All site and Fourier intensities are positive. The polygon through
the complex site values always avoids zero, edges included.

Take the labelled complex ring of [274](../274-shifts/). Measure
the squared magnitudes at the sites and after a unitary Fourier
transform. Keep their order and identify states that differ only
by a common phase. Count winding W around zero by joining the site
values in order and closing the polygon.

For the 13-site example, the numbers of states are

| W | −2 | −1 | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|---:|---:|
| States | 2 | 10 | 20 | 20 | 10 | 2 |

These are counts. A physical probability for each turn would
require assumptions about which states are prepared.

## Why the numbers follow Pascal's triangle

Put a large amplitude at site zero and small ones everywhere else.
Fourier powers determine sums of products at each separation,
called lags. At lag one the two leading products pair site zero
with its two neighbors. Lag two uses its next neighbors, and so on.
Every other product contains **two** small amplitudes.

The two large terms at a lag add like two arrows of known lengths
and known sum. There are two ways to draw them, reflected in the
line of the sum. At the opposite site of an even ring the real
part instead leaves two choices for the imaginary part. In our
[explicit range of readings](PLAN.md#coordinates-for-the-data),
reinstating all the small terms still gives exactly one state per
sequence of choices. Each update shrinks discrepancies between
phase directions by a factor below .06.

For n≥4 put M=⌊n/2⌋. Write the M choices in order as bits.
The alternating phases chosen in the [plan](PLAN.md#why-the-counts-are-binomial)
give a turn contribution whenever neighboring bits match.
A match at positions 1 and 2 adds one. At positions 2 and 3
it subtracts one. Continue alternating. A mismatch gives zero.
For instance on 13 sites the string 001100 gives all three
positive contributions and no negative ones.

Specify which neighbors match. Either starting bit now determines
the rest. Counting mismatches instead of matches at even positions
shifts the sum by b=⌊(M−1)/2⌋. Thus we get **2ᴹ states**, with

    2 binom(M−1, W+b) states at each W from −b through M−1−b.

At n=2 both states have zero turns. At n=3 unequal small amplitudes
give one state with W=0 and one with W=1. These families work at
prime and composite lengths alike. [274](../274-shifts/) shows
the difference when one asks if **every** list is finite.

## What was checked

There was no numerical pilot. The proof set the small-amplitude
scale ε≤1/(128n) and the tolerance 1/1024 in the scaled data.
Two independent programs checked the [frozen tests](PLAN.md#exact-tests).
All 1,524 rounded candidates and 45 controls passed.

* At lengths 2 through 24 every pattern of center choices gave
  the predicted winding by ray crossings. The smallest distance
  between a center direction and the opposite of its neighbor
  exceeded .23, at n=3.
* At lengths 2 through 13 and at 17, the programs checked three
  sets of readings at the maximum ε. After twelve updates the
  largest residual over all cyclic product sums divided by ε
  was below 6.65 × 10⁻¹⁵. Every recorded direction is within
  2⁻³⁴ of the exact solution on its branch by the residual bound.
* Omitting the products between small sites at n=3 left a scaled
  error of 5/384 in both branches. At each length 4 through 24
  a separate control had positive lists and equal totals but
  demanded a lag larger than any compatible state could supply.

[lag.py](lag.py) writes [cases.csv](cases.csv) and
[controls.csv](controls.csv). [check.py](check.py) recomputes
every update from all ordered site products. The saved directions
are pairs of integers in units of 2⁻⁴⁸. The fields `near2`
and `error2` give squared maximum distances from the center
and squared maximum scaled residuals. The argument gives explicit
open sets. It does not bound how often such sets occur or the
maximum number of states at other readings.
