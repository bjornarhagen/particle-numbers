# 371 · Does waiting for the right frame help?

**One frame separated all 30 counts on the
smallest list.** At radius 128, after 128
whole cycles, exactly one of 1,089 settings
worked perfectly. In the ideal quadratic
movie the best score was 22/23, exactly what
we got before starting the movie.

## What the camera sees

The launch arrow at position x laps points
along nx turns, ignoring whole turns. After
t scaled cycles the two movies give

    nx − tn²                          ideal,
    nx − 2tR(√(R²+n²)−R)             radius R.

Measure which of eleven equal bins holds
the arrow. Each bin includes its lower edge.
We tried all positions a/33 and times w+b/33
for a,b from 0 through 32. For each list
scale N we tried whole waits w=0,N,N².

Use the primes in [N,2N) and the composites
left after crossing out the multiples of
primes through ⌊√(10 log₂ N)⌋. Give each class
half the weight in the score. We knew both
lists at each N and optimized the position,
fractional time and bin decisions separately
for each radius and wait. These are fits to
known counts. They give no measure of accuracy
on a new list.

## When a longer wait loses

For the 23 primes and seven composites at
N=128, the scores in the [exact search](radius.csv)
were as follows.

| Clock | First cycle | After 128 cycles | After 16,384 cycles |
| --- | ---: | ---: | ---: |
| Ideal | 22/23 | 22/23 | 22/23 |
| R=1 | 22/23 | 43/46 | 22/23 |
| R=128 | 22/23 | 1 | 22/23 |
| R=128⁴ | 22/23 | 22/23 | 22/23 |

For these same counts even seeing the entire
remainder on division by 33 reached only 45/46.
Every [ideal setting in the menu](polynomial.csv)
depends only on that remainder. The finite
clock can separate counts that shared a mark.

At N=256, radius 256 and a wait of 65,536,
the best score was 542/645. That also exceeded
the whole-remainder score, 541/645. The longest
wait did less well on the next list. At N=1024
and radius 1024 its score of 17459/26578 fell
below the first cycle's 17601/26578.

Of 176 checks, **166 passed and ten forecasts
missed**. The two methods agreed throughout.

| Predicted strict gain | N | What happened | Misses |
| --- | --- | --- | ---: |
| Ideal over launch | 128, 256, 1024 | Equal scores | 3 |
| Longest wait over first cycle and over ideal, at R=1 and R=N | 128 | All tied at 22/23 | 4 |
| Longest wait over first cycle and over ideal, at R=1 | 1024 | Below both | 2 |
| Longest wait over first cycle, at R=N | 1024 | Below first cycle | 1 |

## Which side of an edge?

At radius N⁴ every assignment matched the
ideal one, including hits exactly on bin
edges. The finite clock runs slightly slower
than the quadratic clock. Subtracting its
phase puts the arrow a little **ahead** of the
ideal direction. At an edge this keeps it in
the bin beginning there.

At radius one in the first cycle we tried
approximating the rate by 2n−2. The true rate
is slightly higher, so now the arrow falls
**behind**. At positive times every exact
edge hit of that approximation moved back
one bin. At N=128 there were 10,560 such
changes across the counts and settings.
Both [controls](PLAN.md#two-controls-for-exact-boundaries)
were checked without rounding the angles.

## How long can the camera wait?

The ideal movie repeats every whole cycle.
At one special finite radius [327](../327-retune/)
can display any finite list of preselected
answers by waiting long enough. Our [proof](PLAN.md#instruments-and-predictions)
shows that on these growing lists any such
perfect program with fixed angular resolution
must eventually wait longer than **every
fixed power of N**. It gives no starting N.

More generally, waiting up to N^A cycles for
any fixed A≥0 gives the same limiting scores
as [launch in 365](../365-looks/). Allow any
position, any positive radius, and changes of
settings using all answers so far. Use a fixed
number of looks or a fixed bound of at least
one on the expected number under each label.
The proof also covers certain growing budgets.

For fixed 0<α<1 put T=(log N)^α with natural
logs. Use up to exp(T) cuts per look with
separate answers on edges, or read the whole
angle with fresh uniform error of half-width
at least exp(−T) turns. The best limiting
score is 50% for α≤1/2 and 1−1/(4α) for
α>1/2. When the log of the cut count or
reciprocal error is o(log N), the sharp
general ceiling is 75%.

These sharp upper bounds depend on the gap
estimate for real zeros of Dirichlet L-functions
from the October 2026 preprints of
[Banks](https://arxiv.org/pdf/2610.15483v1#page=2)
and [Kerr](https://arxiv.org/pdf/2610.21099v1#page=1).
We have not checked those proofs independently.
The [older progression estimate](https://arxiv.org/pdf/2108.10878v2#page=1)
with the other classical inputs gives 87.5%
as a general ceiling. Even that bound rules
out perfect programs with a polynomial wait.
The finite scores use no assumption about zeros.

### Why the growth of the clock matters

On each possible sequence of replies, the
chosen settings are fixed. The [inverse
estimate](PLAN.md#inverse-estimate-for-a-single-sum)
shows that a large average of combined arrows
forces the rapidly turning parts to cancel
or to resemble a rational polynomial. It uses
[Green and Tao's one-variable result](https://arxiv.org/pdf/0709.3562v6#page=20)
for the polynomial part. For the remaining
curves we find a derivative large enough to
force cancellation in a sum. The proof keeps
control even when [two radii approach each
other](PLAN.md#keep-nearly-equal-radii-under-control).
It needs a fixed bound on the power A to keep
the derivative orders bounded.

Run `python run.py 371` and
`python -B experiments/371-frames/check.py --details`
from the project root. The [driver](frames.py)
uses integer square roots. The [checker](check.py)
uses bisection and signed clock comparisons.
