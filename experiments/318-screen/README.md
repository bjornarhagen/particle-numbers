# 318 · A prime light can score 92.50% for a simple reason

**The light checks four small primes.** Remove the composites it catches and the rule scores 50%. In the largest test we also removed multiples of 11. Even the best use of the full angle reading then scores only 52.06%.

Give prime and composite equal prior probabilities. Within each group choose uniformly from the same interval. This is balanced accuracy. The largest test used all integers from 32,768 through 65,535. There were 3,030 primes and 29,738 composites.

Start a uniform winding at a known phase. Look 1/210 of a lap from the start. With an angular error of at most 1/1,000 turn the reading identifies the residue of the count modulo 210. Say prime whenever the residue passes checks for 2, 3, 5 and 7. That gives 92.50% accuracy here. The same rule scores 99.02% from 64 through 127, where only one composite passes.

In the largest test, 4,460 composites pass the four checks. Removing multiples of 11 brings that down to 3,779. This screens out multiples of every prime through 12. All the remaining counts pass the four checks, so the light always says prime. Keeping the full residue gives a slight advantage because some residues are still more common in one group than the other.

| Observation in the largest interval | Balanced accuracy |
| --- | ---: |
| Four checks, ordinary composites | 92.50% |
| Four checks, screened composites | 50.00% |
| Best use of the full residue, screened | 52.06% |
| Best use of one noisy quadratic movie angle at √2, screened | 51.73% |
| First read the residue, then choose one of two movie angles, screened | 62.46% |

The [movie test](controls.csv) reads √2 times the squared count in turns, wrapping around the circle, with error uniform within 1/32 turn. In the two-step version, use this reading if the first residue is one modulo three. Otherwise double the movie setting. The best scores allow the decision rule to know the exact distributions. They describe the available information without requiring a learning algorithm.

## What happens in larger intervals?

Use the range from N through 2N−1. Screen out composites divisible by any prime up to the integer part of √(10 log₂ N). **For each fixed observer in the model below, the best balanced accuracy tends to 50%** as N grows. That includes the two-step observer above. The advantage can fluctuate and need never reach zero at any finite N. There is no common rate for all observers.

* The instrument follows the same rule for all ranges. It may randomize and choose each new setting from earlier reports. Its expected number of reports has one upper bound for all inputs. Each reading gets independent uniform noise with a positive width chosen from a fixed finite list.
* It can mix and average field values at different positions and times using the finite weights and continuous processing in [305](../305-movies/). This covers snapshots, the two movie laws there and the fixed nonlinear preparations of [307](../307-forcing/) with bounded time windows per measurement.
* Supplying the count, exact derivatives, preparations growing with the count, an unlimited frequency sorter or ever finer precision as N grows changes the assumptions. The theorem compares the specified populations. It gives no bound for arbitrary choices of examples.

The [proof](PLAN.md#from-harmonic-averages-to-histories) compares distributions of complete noisy histories. Each fixed measurement can be approximated using waves with phase linear or quadratic in the count. For rational phases the two groups approach the same residue frequencies. Irrational phases spread out in both. Handling an irrational phase extremely close to a rational one requires extra care. In the tests an irrational setting close to 1/11 behaved almost exactly like 1/11 throughout.

Without screening, a fixed list of residue checks can score arbitrarily close to 100% in the limit by using a sufficiently long list. The four checks above themselves tend to 31/35, about 88.57%.

## A fixed camera that wins every test here

Read 1/65,536 of a lap from the start with error at most 1/262,144 turn. Every count in the five tested ranges has its own disjoint interval of possible reports. Recover the count and use its known label. This gives **100% on all five screened tests**. The setting was chosen to cover that range. Counts 65,536 turns apart give the same distribution of reports. The limiting result still applies to this fixed instrument.

Run `python run.py 318` or `python -B experiments/318-screen/check.py --details`. All [five population comparisons](distributions.csv) and 15 movie pairs passed the [planned checks](PLAN.md#attempts-to-defeat-the-conclusion). The [driver](screen.py) sweeps the edges of the error intervals. The [checker](check.py) counts their centers inside moving windows. Columns marked TV give total variation distance. The best balanced accuracy is (1+TV)/2.

## Post-study corrections

The plan refers to one fixed error width in [305](../305-movies/PLAN.md#the-class-of-measurements). Our two-step test uses two fixed error limits, 1/1,000 and 1/32 turn. The same proof covers a fixed finite list. Smooth each noise density to the same error tolerance and take the largest of their density bounds and support sizes. The bounds on complete histories then apply unchanged.

The original code rounded log₂ N down before multiplying by ten. That gives the right cutoff at all five tested powers of two, but at N = 5,000 it gives 10 instead of 11. The driver now uses log₂(N¹⁰) and tests both sides of cutoff changes. The checker verifies each saved cutoff directly with integer powers. The five comparisons are unchanged.

### Why a small advantage can survive every finite test

Look at an irrational fraction of a lap, say x = √2−1. Give the reading a uniform error of up to 1/32 turn. Each count n spreads its reports over an arc with ends at nx ± 1/32, wrapped around the circle. Two different counts cannot share an endpoint. That would make a nonzero integer times x rational.

Whenever both groups are nonempty, the prime report density jumps at each end of a prime arc. The composite density stays constant nearby. The two densities therefore differ on an interval, however short. The best balanced accuracy stays above 50% in every such finite test even though it tends to 50% as N grows.
