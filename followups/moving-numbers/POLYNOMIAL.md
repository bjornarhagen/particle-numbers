# Where did each part of the answer go?

Experimental · [One gap](METER.md) · [Simulation](polynomial.py) · [Independent check](contact_check.py) · [Reader choices](READERS.md)

**The place where two pulses wait can label a term in a calculation.** Take A = 2+x and B = 1+2x. The first packet has two units labeled 0 and one labeled 1. The second has one labeled 0 and two labeled 1. Give the packets the spacings described below. The integrated excess on edges 0, 1 and 2, divided by two, is 2, 5 and 2. Those are the coefficients of the ordinary product.

The placement of a unit encodes its exponent. Counting two packets' meetings by the **sum** of those exponents implements polynomial multiplication. This is discrete convolution. Conventional [systolic designs](https://www.eecs.harvard.edu/~htk/publication/1984-kung.pdf#page=9) also arrange which operands meet through motion and timing. Our mechanism uses repeated units, saturation and position records.

## A fixed launch convention

Choose a maximum degree d and a maximum number K of units per input. Use the [calibrated gap model](METER.md), including the previous row one step farther out. The coefficients are nonnegative integers. For each input list one exponent per coefficient unit.

* For the train moving right, order the exponents pᵢ from largest to smallest. Put unit i on edge −D−i+2pᵢ.
* For the train moving left, order qⱼ from smallest to largest. Put unit j on edge D+j+2qⱼ.

Here D=2d+4 and both indices start at zero. The two inputs are prepared independently. The same-direction gaps between occupied edges are odd and the two front coordinates have the same parity. Thus all successive rank offsets in the [ordered-coordinate description](TRAINS.md) increase by one. In particular every opposing pair has one extra tick of contact. This reasoning uses the [gap field](GAPS.md) with M=8080, where arbitrary stacks are allowed.

Before meeting j, right mover i has accumulated j delays. Left mover j has accumulated i. Equating their positions gives

    first tick     D+i+j−pᵢ+qⱼ
    edge           pᵢ+qⱼ.

The first ticks increase strictly along each row and column. Each hold contributes to exactly two rows, even when several contacts coincide in a stack. Thus half the time sum of gap minus normalized impulse at edge k counts precisely the pairs with pᵢ+qⱼ=k. Denote this count by Cₖ. It is the k-th coefficient of AB.

## A linear measurement using only positions

Suppose there are n and m pulses. At any edge between the starting fronts, every pulse contributes one visit plus one extra for each time it holds there. Each hold involves two pulses. Write Lₖ for the time sum of (xₖ₊₁−xₖ)/8080. On the observation band from 0 through 2d,

    Lₖ = n+m+2Cₖ.
    L₋₁ = n+m.
    Cₖ = (Lₖ−L₋₁)/2.

Edge −1 is clear of all contacts. The formulas still hold for empty trains. The observer uses additions, subtractions and fixed scaling. The [position replay](positions.py) never passes an impulse to its measurement. A constant position offset or common velocity shift cancels in the differences.

Observe from tick 0 through D+2d+2K+3. At worst a pulse needs to cross the observation region after starting K−1 extra sites away and waiting K ticks. The window covers this with spare ticks. Put each free endpoint farther than that window length plus 2d from the origin, as the program does.

## Can we skip samples?

Yes. Two clear reference edges suffice to read all the coefficients from only the even ticks or only the odd ticks. Use edge −2 for even k and −1 for odd k. Subtract the corresponding reference total from the total at k. No division by two is needed on this schedule.

To see why, let Qₖ be the alternating sum of the gap on link k in normalized units. The excess over the impulse comes in equal adjacent pairs, so the alternating sum of the normalized impulse equals Qₖ too. Take the alternating sum of the gap recurrence over the complete passage. The two blank margins give

    −4Qₖ = Qₖ₋₁ − 2Qₖ + Qₖ₊₁.

On the two clear reference links every pulse arrives on the opposite parity from its arrival one link away. Thus Q₋₂=−Q₋₁. The recurrence gives Qₖ₊₁=−Qₖ through the full band. Subtracting a reference of matching spatial parity cancels the alternating contribution.

Alternatively use only edge −1 for reference and alternate the sampled tick parity from link to link. The [staggered replay](staggered.py) checks 729 short pairs and 28 longer ones on both schedules of that kind. Using the same tick parity everywhere with only one reference can report a nonzero result for 1 × 0. The [two-reference check](half_rate.py) verifies whole snapshots on every other tick in an independently normalized implementation.

## Limits

The rule gives a finite program for each input capacity. The lattice diameter and observation duration are both proportional to d+K+1. A serial simulation can spend quadratic work, while a parallel path still needs time, simultaneous storage, and one accumulator per coefficient for the full result. Integer precision and movement of information matter. This does not establish a faster way to multiply.

For these tests degrees and capacities are supplied, the input order is fixed, and the chosen scale deliberately makes the force a sign function. The result is exact for the specified inputs. The [next test](READERS.md) checks what happens when we identify different recorded polynomials with the same number.

## A simpler explanation to rule out

For binary inputs the exponents within each packet are distinct. The launch distances between same-direction neighbors are at least three. The rank argument then bounds gap heights by two. The calibrated 8080-unit step can be replaced here by a one-unit step on background 45. At heights 0, 1, 2 the normalized response is 0, 1, 1. The force cap is never needed in the measured region.

At background 44 the corresponding responses are 0, 1, 2. With the same binary launch, the dynamics of the gaps are linear. An overlap lasts one tick and contributes nothing extra to the integrated gap difference. In [64 marked bit pairs](control.py), changing only the spacing from 45 to 44 erased the joint signal in the linear observer every time.

Omit the rank offsets −i and +j instead, and an ordinary linear wave can overlap at precisely pᵢ+qⱼ. A nonlinear observer counting double heights can recover the answer. This separates the work of the force from the work of the detector. [Squier and Steiglitz, 1994, figure 5](https://content.wolfram.com/sites/13/2018/02/08-5-1.pdf#page=7) already describe particle multiplication by bit-level convolution with a stream of processors. There is no priority claim for computing by collision.
