# 347 · What does it cost to write the answers into the waves?

**One arrow can display any supplied list of yes or
no answers.** To set the clocks, compare each label
with the one two places farther along. Each difference
needs at most three shifted movies. The same rule
works for primes, squares or any list you make up.

For counts **2 through 513**, we marked all 97 primes.
There were 144 differences two places apart. After
combining repeated settings, we needed **282 movies**.
Together these took 81.9 scaled cycles at radius
one. In parallel each took at most 0.725 cycles.
The final direction was always within 0.067 turn
of its target. We supplied the prime labels first.
The observer sees the answer stored for the unknown
count.

## Try the list 001

For the first two counts aim right. For the third
aim left. Number the places i=0,1,2. If the first
possible count is two, i is the count minus two.
We can remove those two turns from a wave by
subtracting the directions of a known two-turn wave
at every place around the ring.

Start three movies, shifting the counts to i, i−1
and i−2. At the origin compare each arrow with
its starting direction. In the units
of [344](../344-carriers/) the speed for count x is
twice g(x)=√(1+x²)−1. Set the three clocks to
0.15, 0.425 and 0.15 cycles. Choose the comparison
directions to get the signs below. Add a quarter
of a turn per place in the list, using one position
on the initial wave.

    angle = i/4 − 0.30 g(i) + 0.85 g(i−1) − 0.30 g(i−2).

The three angles in turns are about −0.019, 0.001
and 0.481. The first two point nearly right, the
last nearly left. We can add the directions by
multiplying the arrows before reading the result.
The calibrated reference, the shifts and the
separate movies all count as preparation.

## Why compare labels two places apart?

Imagine drawing the target angle as we move along
the list. Each next label either keeps the angle
or adds half a turn. For 001 the line stays flat
then climbs. It changes slope just where the two
outside bits differ. This works for any three
consecutive bits. Each change of slope uses the
same three movie settings as above, reversing
all signs when a rising line flattens.

An overall straight line needs only one position
and a known rotation. That covers 010101 by itself.
Count the changes of slope and call the result D.
For any list, the [three-shift rule](PLAN.md#three-shifts-per-disagreement)
keeps every angle within a tenth of a turn. That
leaves room for a further reading error of 0.15
turn before right and left can become confused.
The worst error, about 0.09931745, occurs already
in **001001110**. Changes of slope alternate in
sign. That limits how much the small errors in
each group of three can reinforce one another.

Conversely, each change of slope costs time. The
change in the change of the target angle is half
a turn there, even after allowing extra whole turns.
Each movie has only a limited amount of bending
to spend per cycle. Consequently [total movie
time](PLAN.md#a-lower-bound-that-survives-wrapping)
must grow at least in proportion to D at any fixed
error allowance below 1/8 turn.

That cutoff is exact for a rule covering every
list. In 00110011… every comparison two places apart
differs, yet i/4−1/8 fits within exactly 1/8 turn
everywhere. Allow equality and no movie is needed.
Insist on strictly less and the same list needs
positive time, which can be arbitrarily small.

Prime labels are different. Multiples of two and
of three above three must all return to the same
side. That [limits the slope](PLAN.md#why-the-prime-list-still-costs-time-at-wider-tolerances)
near each prime if we try to spend too little
time there. Even allowing almost a quarter turn,
at any fixed positive margin from the decision
boundary, total time on a long initial range must
grow at least in proportion to the number of primes.
Our construction achieves that order. For a smaller
allowed error than 1/10, [more shifts per change](PLAN.md#few-lanes-at-any-fixed-positive-tolerance)
suffice at any fixed positive tolerance.

## Does one clock do as well as many?

If we can wait, [345](../345-unitclock/) already
gives one movie that can display any such list
from count two onward. Picking the wait requires
knowing the list. Here we bound the run of each
movie and allow many to run at once. Either
choice can give one final direction.

Suppose we want the result to stay strictly within
1/8 turn even when the clocks run a little fast
or slow. With m possible counts and D>0, the best
allowable **independent** fractional error has
order 1/(mD), assuming the original angles are
within 1/10. Errors can all conspire to move the
final arrow the same way. Splitting each movie
into shorter runs in parallel preserves that risk.

A **shared** fractional error preserves cancellations.
For the 512-count prime example, separate clocks
can each err by one part per million. Two parts
per million can spoil the guarantee. A single
shared error of one part per thousand is safe.
These [thresholds](stress.csv) assume exact positions
and references. A small position error in laps is
multiplied by the count when it reaches the arrow.

### Why 19 timing predictions missed

We tested two particular error allowances on each
of 24 examples. For independent clocks we tried
1/(8mD) and expected only squares and the single
switch to pass. For a shared error we tried 1/(2m)
and expected every list except primes to pass.
This table gives the actual lengths that passed.

| List | Independent clocks | Shared error |
| --- | --- | --- |
| Primes | 16, 32, 64 | 32, 64, 128, 512 |
| Squares | 16, 32, 64 | 32, 128, 512 |
| Zeros then alternating from one | All six | All six |
| Repeated 0011 | 16 | 16 |

Seven misses concerned independent clocks and
twelve the shared error. The proved safe choices
1/(100mD) and 1/(20m) held throughout.

Here is our explanation **after scoring**. Each
site has a different amount of room left before
the boundary. For independent clocks divide that
room by the sum of the absolute contributions to
the angle. For shared error divide by the absolute
value of the signed sum, ignoring zero sums. The
tightest ratio wins. Counting D and m alone misses
both the remaining room and the cancellations.

For example, for squares the independent threshold
multiplied by mD was 0.146 at length 64 and 0.120
at 128, crossing our cutoff of 0.125. The greatest
nominal error actually fell. The clock terms matter
even when the original answers get closer.

The shared error for squares has a striking pattern.
The straight line in the preparation has slope one
quarter times the number of label changes at the
**first and last steps**. This follows from the
absolute values in [the formula](PLAN.md#three-shifts-per-disagreement).
Subtracting their slopes at the left end gives
the average of the two end slopes of the target.
The extra constant has no effect on this average.

* At length 64 the counts end at 64, 65. The
  last step changes label. The straight line rises
  by 1/4 each step. The movie terms have to cancel
  much of this rise.
* At length 128 the counts end at 128, 129. The
  last step keeps its label. The line is flat.
  Over the whole list the target gains just one
  turn per isolated square, ten turns here.

The same change occurs at the other tested powers
of two. That is why the shared tolerance can differ
so much even after multiplying by the length.

For repeated 0011 we can pin down a failure at
every tested length from 128 on. At the fourth
site the line is flat at m/8−1/4 and the target
has risen to 1/2. The nominal error there exceeds
0.067. Indeed the [residuals](PLAN.md#the-worst-possible-angular-error)
give at least (r₀−2r₁+2r₂−r₃+r₄−r₅)/4 by the
decreasing alternating tail. The movie terms must
therefore cover a distance of at least m/8−0.85.
A shared error of 1/(2m) can add over 0.059 turn
in the adverse direction. Together that exceeds
the allowed 1/8.

## What if the angles have to land exactly?

We tried two [exact settings](exact.csv). The first
fits the rising target with an overall straight
line supplied separately. The second fits zero
and half a turn directly, without adding whole turns.
Then a shared fractional error just below 1/4 is
always safe. Reaching 1/4 can move a selected angle
onto the rejected boundary.

Compare total time in scaled cycles at length 64,
rounded to two decimal places.

| List | Three shifts per change | Exact rising target | Exact zero or half |
| --- | ---: | ---: | ---: |
| Primes | 11.80 | 14.77 | 94.49 |
| Repeated 0011 | 44.95 | 87.64 | 25.23 |
| Zeros then alternating | 0.73 | 1.45 | 91.55 |
| Parity | 0 | 0 | 181.06 |

The first exact fit can keep total time proportional
to D. It may use a shift at every interior site.
For the single switch from zeros to alternating,
D stays one. Requiring a fixed positive tolerance
to a shared clock error now forces total time to
grow in proportion to the length. The two kinds
of error put different demands on the settings.

Run `python run.py 347` and then
`python -B experiments/347-wiring/check.py --details`.
The [driver](wiring.py) and [checker](check.py)
agreed on [1,016 words](labels.csv), 24 timing
comparisons and 20 pairs of exact fits. All other
[planned predictions](PLAN.md#checks-before-scoring)
held. W is twice total movie time. W20 stores 20W.
Columns ending in 9 store billionths rounded down.
The two timing columns scale the independent and
shared thresholds by mD and m respectively.
