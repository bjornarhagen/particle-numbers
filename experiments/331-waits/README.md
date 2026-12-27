# 331 · Can waiting a power of the range help?

**No fixed power suffices.** Suppose a camera must tell
which of two lists a hidden count came from. Even if it can
change its position, radius and next reading time after each
answer, its best accuracy tends to 50% for every fixed power
limit on the wait. This includes, for example, waits as long
as the sixth power of the lower end of the range.

As in [327](../327-retune/), toss a fair coin to choose a
list. Pick a count uniformly from that list in [N,2N).
One list holds primes. The other holds composites left after
removing multiples of primes through ⌊√(10 log₂ N)⌋.
Each reading adds a uniform error in [−ε,ε] turns for
fixed 0<ε≤1/2. The errors are independent of each other,
the count and the camera's private seed. Keep the expected
number of readings bounded under both lists. The camera
may know both lists and even which of about N^(1/4) equal
blocks contains the hidden count.

There is a cost even for a rule that usually stops early.
For example, to keep 60% accuracy at large N the chance
of waiting beyond N⁶ must be at least **20% up to a
vanishing error**, on each list separately. The same
holds for any fixed power in place of six. Stop the
camera before its first longer wait. On paths that never
asked for a longer wait, the two lists give nearly the
same probability for each decision. To make up the
20-point gap needed for 60% accuracy, sufficiently many
paths must request that longer wait.

This is a limit as N grows. We give no starting N at
which any particular accuracy becomes impossible.
[327](../327-retune/) showed how a prepared table of
answers can be encoded in one reading with unlimited
waiting. The new result puts a necessary cost on that
idea even if a different method uses several readings.

## Why long waits still look alike

The camera sees a noisy angle in turns, n x−t νₙ(R),
where n is the hidden count, x the position, t the time,
R the radius and

    νₙ(R) = 2R(√(R²+n²)−R).

Inside each short block, a polynomial in n follows this
angle to within a vanishing fraction of a turn. Its degree
can depend on the permitted power of N. It stays fixed as
N grows, and the error bound works at every positive radius.

A [short-interval theorem of Matomäki, Shao, Tao and
Teräväinen](https://arxiv.org/pdf/2204.03754#page=3)
compares primes with numbers left by a different screen,
uniformly for polynomial phases of fixed degree. The
[proof](PLAN.md#why-the-two-screens-can-be-compared)
accounts for the difference between the screens. At
each possible history the camera's settings are fixed.
After slight smoothing, the likelihood of that history
is a sum of polynomial phases with controlled weights.
The comparison therefore works even with feedback.

## What the exact checks found

The [angle test](taylor.csv) uses blocks ending at
X+X^(3/4), with X=2^(4j). It takes K=4(a+2) nonconstant
terms of a square-root expansion for a wait X^a. The
largest error among seven tested radii was below 1/64
turn exactly when j≥K on this grid. At j=4 and a=0
the first omitted term peaks at radius X/4. The actual
error was slightly larger at radius (X/4)√(129/128)
than at X/4. The alternating terms cancel a little less
at that larger radius. The test uses the full retained
terms. The proof can also drop powers above degree K
after expansion without changing convergence.

For the [second test](cubes.csv), place four or eight
integers at the vertices of a square or cube. Start at
one integer and add a fixed step for each axis. Average
the product of differences between the two screens at
the vertices. A large prime contributes only if the
vertices where it matters satisfy a relation. The
leading term in the [limit](PLAN.md#which-terms-survive-the-subtraction)
comes from one prime accounting for every vertex.

The finite test uses every residue of each prime below
32 and varies the smaller cutoff z. **One prediction
missed.** At z=13 the one-prime terms accounted for
92.66% of the cube result, below the predicted 95%.
At z=17 the share rose to 95.65%. The asymptotic
formula compares two growing cutoffs. It gives no
95% guarantee at either of these finite settings.

### Why the share fell short

This explanation came **after scoring**. In a cube one
prime can account for four vertices and another for the
other four. Take a face and its opposite, or a diagonal
square and its complement. For instance the vertices
with first two coordinates equal form a square, and
those with unequal coordinates form another. There are
six faces and six diagonal squares to choose from.

As in the square control, any three vertices in one of
these squares are independent in the modular average.
The fourth obeys their parallelogram relation. This
gives the contribution 1/(p−1)³ at prime p. With the
common small-prime multiplier removed, the complementary
pairs alone contribute

    12 Σ_{z<p<q<32} 1/[(p−1)(q−1)]³.

At z=13 these pairs explain **73.27% of the mixed
contribution**. Adding just these terms to the one-prime
part already drops its share to 94.51%. At z=17 the
same comparison gives 96.65%. The [checker](check.py)
also recovers these numbers by pairing the four-vertex
terms in the modular rank calculation.

Run `python run.py 331` or
`python -B experiments/331-waits/check.py --details`.
The [driver](waits.py) uses square-root bounds and
enumerates modular cubes. The checker uses alternating
tails and ranks. They agreed on all 140 phase errors
and 22 complete-period averages. Of the original checks,
282 passed, one missed and none remained unresolved.
