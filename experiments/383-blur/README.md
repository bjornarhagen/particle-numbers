# 383 · When does a tiny blur erase a grid signal?

**A blur of 13.25% of one wavelength took a
perfect score down to 74.11%.** The camera
combined the same 57 sites and kept the same
noise and decision rule as [380](../380-grids/).
Each site now averages over a narrow region.

## Why the square 289 gets harder to see

On counts 256 through 511, cross out multiples
of 2, 3, 5 and 7. Average the launch projections
on each of four grids of sizes 11, 13, 17
and 19. Only the combined mean reaches the
camera, with uniform error between −1/8 and
1/8. Call composite above 1/8.

The square 289 gives one hit, on grid 17.
At exact sites the combined signal 1/4 lets
the camera detect it with probability one.
Give every site a Gaussian profile with
standard deviation σ laps. The arrow turns
n times per lap, so the profile reduces
the signal by the factor

    exp(−2π²σ² n²).

At the quoted 13.25% blur the signal for
289 keeps about 64.30% of its strength.
Its chance of detection also falls to
64.30%. Primes still give zero signal.

## What the same blur costs across lists

Use [N,2N), screening through ⌊√(10 log₂ N)⌋
and giving each label half the score. The
reference wavelength is 1/N lap. A blur
of 13.25% means σ≈0.1325/N. Near the end of
the list the same width covers almost twice
that fraction of the local wavelength.

| Blur as % of 1/N | 57 sites at N=128 | 57 sites at N=256 | Split at N=65,536 | Repeat at N=65,536 |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 100.00% | 100.00% | 75.83% | 70.40% |
| 6.63 | 96.95% | 91.20% | 71.82% | 68.10% |
| 9.37 | 94.62% | 84.20% | 68.52% | 65.78% |
| 13.25 | 84.39% | 74.11% | 63.28% | 61.73% |
| 18.74 | 67.02% | 62.10% | 56.90% | 56.37% |
| 26.50 | 54.61% | 53.37% | 52.13% | 52.06% |

On the largest list use the first eight
prime grids above 12. The split uses two
groups of four with **204 site uses** in
total. Repeating the combined average twice
uses 406. The split wins in every row.
With independent noise the probability of
missing both times multiplies. If neither
group guarantees detection, repeating the
full mixture squares the mean of the two
miss probabilities. This is at least their
product.

The [full comparison](readings.csv) also
gives more weight to smaller grids in one
reading of all eight. At widths 13.25% and
18.74% this beats using equal weights on
eight but loses to using just the first
four on every list. The width parameter b
in that table gives σN=√(b log 2/(2π²)).
All 368 checks passed.

## What happens as the lists grow?

For any fixed positive width in laps,
the best score tends to 50% with the
budgets below. Now let both the width and
the error shrink. Write L=log N using
natural logs and take σ=c√(log L)/N.
With one reading, unlimited grids and
uniform error of half-width 1/(4L) the
[best limiting scores](limits.csv) are

| D = 2π²c² | 0 | 1/16 | 1/8 | 1/4 | 1/2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Score | 75.00% | 70.61% | 63.80% | 54.11% | 50.00% |

More generally let the noise half-width be
1/(4L^α). Allow up to L^γ readings with
L^κ grids and L^β nominal positions each.
At the relative count y=n/N set

    h=min(α+γ−D y², κ+γ, β, (β+γ)/2).

Drop terms for absent hardware caps. Use
50% for h≤1/2 and 1−1/(4h) otherwise.
The best limiting score is the average of
these values over 1≤y≤2. The [proof](PLAN.md#upper-bound-on-each-block)
also covers settings selected from earlier
answers and a fixed multiple of L^γ as an
expected budget under both labels.

The observer has no separate indication of
y. With one reading, [weights within a
constant factor of 1/p](PLAN.md#one-reading-without-the-block)
on prime grids of size p cover the needed
scales at once. The model assumes a known
spatial profile and precise centers. It
charges one integral per site and leaves
the cost of realizing the profile open.

Run `python run.py 383` and
`python -B experiments/383-blur/check.py --details`.
The [driver](blur.py) uses successive square
roots for the blur factors. The [checker](check.py)
uses the exponential series and a separate
integration of the limiting scores.
