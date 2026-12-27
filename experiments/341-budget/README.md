# 341 · How many times should we look?

**Changing the next setting after a reading can improve
the accuracy gain by a factor of order log m**, where m
is the number of readings available. This holds as m
grows in the range studied here. The key saving is easy
to try with just two readings.

## Try it with two yes or no answers

Toss a fair coin to choose between two boxes of targets.
In box A every target is ordinary. In box B each target
has an independent 1 in 11 chance of being special.
It stays that way for the whole game.

* A special target always says yes.
* An ordinary one says yes with probability 31/121,
  about one quarter, independently on each reading.

Guess which box you have. If you decide in advance where
to look twice, the best rule here is to try two different
targets. Guess B on any yes. This is right about **54.80%**
of the time.

Now try one target. On a yes, read it again. On a no,
move to a fresh target. Guess B if the second answer is
yes. Accuracy rises to **55.67%**. A no rules out a
special target, so you can spend the remaining reading
elsewhere. A yes makes the first target worth another
look. In box A the chance of a final yes is still 31/121.
In box B it rises by 200790/1771561. With a fair coin
half that gap is your gain over 50%.

This is a **binary toy model** with p=11 and L=1/4.
The [two labels](PLAN.md#separate-toy-model-with-yes-or-no-answers)
imitate one aspect of noisy angles. The observer here
can only choose a target and receive yes or no.

| Readings | Best fixed allocation | Fixed accuracy | With feedback |
| ---: | --- | ---: | ---: |
| 1 | 1 | 53.4% | 53.4% |
| 2 | 1+1 | 54.8% | 55.7% |
| 4 | 2+2 | 57.6% | 60.1% |
| 8 | 2+2+2+2 | 62.1% | 68.8% |
| 12 | 2+2+2+3+3 | 64.9% | 75.7% |

The entries in each allocation give the numbers of
readings per target. All rows use the same two boxes
and the best final guess from the answers received.
For example, a single final yes need no longer suffice
when there have been many previous failures.

## How this relates to the angles

The actual game uses [the two lists in 334](../334-rate/).
Draw a count n uniformly from either the primes or the
screened composites in [N,2N), with equal chances for
the two lists. The screen removes multiples of primes
through z=⌊√(10 log₂ N)⌋.

Choose a prime p just above z. Look at time zero at a
random position j/p of a lap, where j is uniform from
0 through p−1. The angle n j/p wraps onto a circle,
then gets a uniform error up to L/2 turn either way.
Ask if the reading lies within L/2 turn of zero.

* An n divisible by p always gives yes. This is
  possible for some screened composites.
* Otherwise the ideal angle is uniform on the p-point
  grid. The chance of yes is close to L. For p=11
  and L=1/4, only zero and the four nearest grid
  points can contribute. Averaging the overlaps gives
  [1+2(1−4/11)+2(1−8/11)]/11 = 31/121.

Use fresh random positions each time. If the readings
must be decided in advance, spend about log m divided
by log(1/L) readings on each p. That many yes answers
in a row are rare enough that testing many primes
still gives few false alarms. With feedback we can
move on after the first no, usually in just a handful
of readings. This lets us try many more primes on
the same budget.

## How much can the best camera gain?

For fixed 0<L<1, use at most m readings with
1≤m≤C log z for any fixed C. The best accuracy gain
**over 50%** has these orders as N grows.

| Settings | Order of gain |
| --- | --- |
| All fixed in advance | m / (z log(2m)) |
| Chosen using previous reports | m / z |

Both gains still tend to zero. In fact, sustaining
any fixed positive gain requires the **expected**
number of readings divided by log z to grow without
bound. The results leave the leading constants for
growing m open in the full angle game.

The proof allows real positions, any positive radius,
waits up to any fixed power of N and even polynomial
phases of bounded degree. The camera has the two lists,
the short block of possible counts and the **full**
noisy angles. The upper bounds therefore have to rule
out better uses of all this information.

* For [feedback](PLAN.md#compare-the-densities-before-integrating)
  the distribution of each possible history can
  involve only order m primes above the screen that
  affect the comparison. The primes can change with
  the history. Conditioning on their nonzero residues
  increases the probability density by a factor at
  most 1 plus order m/z, apart from small errors.
* For [fixed settings](PLAN.md#why-fixed-settings-lose-a-logarithm)
  the same primes serve across all histories. The
  proof measures how much the report density changes
  when just one of them divides the count. The total
  information available for these changes is bounded
  by a constant times m. Strong evidence for individual
  primes uses this budget quickly. The smaller changes
  largely cancel one another.

## What the finite checks establish

For the toy boxes, [staying until the first no](PLAN.md#exact-feedback-policy-for-the-toy-model)
is optimal for **every** budget. With one reading left,
the longest unbroken run of yes answers gives the
greatest spread in the evidence. With more readings,
moving an early test of a different target to the end
of that run leaves at least the same options.

The [adaptive table](adaptive.csv) checks this against
all choices in the finite models. For fixed settings we
asked whether **at least one** optimal allocation has
group sizes differing by at most one. All 45 cases had
such an allocation. The `winners` column of the
[fixed table](fixed.csv) also shows that each case had
a unique winning partition.
The tables give probability gaps, so add half an entry
to 50% to get accuracy.

Run `python run.py 341` or
`python -B experiments/341-budget/check.py --details`.
A structural check caught an omitted ordinary yes
probability column before any scores were saved. After
the fix, the full rerun of the [driver](budget.py)
and independent [checker](check.py) agreed on all
45 adaptive and 45 fixed cases. **All 198 checks passed.**
The angle results rely on the proof. These tables cover
only the binary model.
