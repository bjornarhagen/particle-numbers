# 291 · What can a few arrows tell us about a number?

Draw one unit arrow at each position x around a circle. Count both
position and arrow direction in turns. The arrow at x points at nx
modulo one turn. Supply a positive integer n. Its value is the winding
of this continuous wave. Every arrow has brightness one.

Can a fixed view pick out the primes? A competing explanation is that
the view reads remainders. For instance, the arrow halfway around
points forward for even n and backward for odd n. [26](../26-harmonics/)
used a related symmetry in a moving wave. Here the circle stays still.
The input is the number of turns. In [97](../97-bispectrum/) the prime
question concerned the number of slots in a different instrument.

Give the observer exact positions, a calibrated zero direction and m
labelled point sensors. Each reports a direction with an arbitrary
error of at most ε turns around the circle, independently allowed at
each point. A guarantee must hold for **every** allowed reading.
Assume 0<ε<1/4. No number, scale bar for wavelength, derivatives,
Fourier labels or additional pictures reach the observer.

## Which questions have guaranteed answers?

Write ‖x‖ for the distance to the nearest integer. For fixed sensor
positions x₁,…,xₘ define

    d(h) = max_j ‖h x_j‖,    D = {positive integers h with d(h) ≤ 2ε}.

The readings allowed for n and n+h overlap precisely for h in D.
Midpoints along the shorter arcs work even at equality. For the
converse use the triangle inequality separately at each sensor.

**Prediction.** The labels that can always be read are exactly the
functions of the remainder of n on division by g, the greatest common
divisor of D. This describes what the readings determine. Finding the
label from them can still take work.

* Take Q=⌈1/(2ε)⌉. Put the Qᵐ+1 vectors of readings for 0,…,Qᵐ
  into Qᵐ equal half-open boxes. Two share a box. Their positive
  difference is in D, so g exists.
* An unambiguous label must agree across every gap in D starting
  anywhere. A finite subset already has gcd g, since successive
  decreases of a positive divisor must stop. Write g as an integer
  combination of these gaps. Add the positive terms first, then
  subtract. This path from n to n+g stays positive. Thus the label
  repeats with period g.
* Conversely any two counts consistent with a single reading agree
  modulo g. This permits a unique answer for every such label on
  valid readings. Agreement along a chain need not mean that a
  single reading fits both ends.

**Even choosing the next point after each answer cannot guarantee
primality.** Take any prime p. Follow a deterministic observer until
it stops on the exact answers for p. For the m points on just this
path, repeat the box argument with positions p x_j and Q=⌈1/ε⌉.
Some 1≤h≤Qᵐ gives ‖hp x_j‖<ε at every point. The composite p(1+h)
can give the identical answers in order, including the same stop.
No common bound on the stopping time is needed. This allows the
number of observations to vary, provided the observer stops after
finitely many on those exact answers. Zero observations also fail.
This is a worst-case statement. It does not estimate average accuracy
under random errors.

With zero error even one irrational position has different readings
for all counts. Following the entire continuous curve also gives n
by counting turns. Those operations have different requirements.
For comparison, a pixel averaging the complex arrows across an arc
of fixed width w>0 has length |sin(πnw)|/(πnw). With any positive
absolute error allowance on that complex mean, zero eventually
fits every count. A pixel averaging brightness always reads one.
Neither model covers all possible measurements on a wave or cloud.

## Tests fixed before scoring

1. Use ε=1/32 turn (11.25°). In `views.csv` scan all positive gaps
   through 4096 for each row. Report the first overlap, the overlap
   count, the running gcd's final value and the first gap by which
   it reaches that value. Predict the following unrestricted periods.
   Let a=(3−√5)/2, the angle in [75](../75-places/).

   | Positions | g | Reason |
   | --- | ---: | --- |
   | 1/2 | 2 | Opposite arrows for different parities |
   | 1/2, 1/3, 1/5 | 30 | Even the smallest nonzero difference is at least 1/5 |
   | a | 1 | Gaps 8 and 13 overlap |
   | a, 2a | 1 | Gaps 21 and 34 overlap |
   | a, a+1/2 | 2 | Gaps 8 and 34 overlap. An odd gap gives directions half a turn apart in the two gap readings, so at least one misses zero by ≥1/4 |

   The small gaps are hand-selected from familiar near returns.
   For the last row the difference between the two arrows directly
   reveals parity even with an unknown common phase. The classification
   above uses the calibrated model.

2. In `twins.csv` take **every prime from 11 through 97** at each
   of the five views. Search upward for the first composite that
   allows a shared reading. First require the same parity and h≤256.
   Separately require the same remainder modulo 30 and h≤4096.
   The latter pairs all pass the usual tests for divisibility by
   2, 3 and 5. Save the gap, composite and maximum direction difference
   in turns, or a miss. Predict success for every row of both tests.
   This finite forecast is stronger than the existence proof. Test
   the full grid of primes, including repeats of gap values. No
   statistical independence is assumed. The example 7 and 15 for
   a,a+1/2 suggested the first test and is outside scoring.

3. In `bounds.csv` try m=1,2,3 sensors at x_j=1/4ʲ for j=1,…,m.
   Take n=1,…,4ᵐ, then add one more count. For ε of 44.8° and 45°
   enumerate every pair and report the closest separation, number
   of overlapping pairs, first overlapping pair in increasing
   lexicographic order and number of those pairs with opposite prime
   labels. Treat one as nonprime.

   At 44.8° predict perfect recovery on the original range and just
   one overlap on extending it. In a nonzero gap below 4ᵐ, divide
   out every factor of four. The next sensor differs by at least
   a quarter turn. At gap 4ᵐ the readings repeat. At 45° predict
   every consecutive pair overlaps, so no nonconstant label survives
   on either range. Test this separately from counting all pairs.

   The 44.8° tolerance was selected to make the capacity check sharp.
   Disjoint error boxes in m directions have total volume at most one.
   Hence at most ⌊(360/(2·44.8))ᵐ⌋=4ᵐ counts can be distinguished
   for these m, at **any** fixed positions. This bound concerns
   recovery of the count. A two-label task could need less.

Use standard Python in `eyes.py` and an independent `check.py`.
Bound irrational angles by rational enclosures for one calculation
and use exact comparisons by squaring for the other. Check equality
at closed error limits without floating point. Report direction
differences to nine decimal places. Recheck prime labels independently,
for example by a sieve and trial division. The wave tests receive
only directions. Arithmetic supplies the reference labels and the
paired challenges.

Reject each forecast at its first contradiction and keep all other
rows, including misses. An unresolved rounding or classification
comparison precludes the affected numerical claim. Compare the
cost of drawing the wave, aiming the sensors, resolving directions
and converting a reading into a label with simply doing arithmetic
on a supplied count. We have used hand calculations for the designs
and examples above. No scored scan has been run.
