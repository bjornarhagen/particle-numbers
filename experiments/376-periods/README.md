# 376 · Which dips start to move first?

**On a ring with two identical dips the
fastest growing motion fills one in as it
deepens the other.** With six dips the
winner can repeat every three cells. The
answer depends on the shape of the wave.

Take a stationary wave whose length varies
smoothly and stays positive, with positive
current. A cell runs from one minimum length
to the next. Let m cells close the ring.
Allow a phase advance across each cell
provided the wave makes a whole number of
turns around the ring. Add a small change
to position or velocity and consider its
linear evolution under the damped wave
equation of [355](../355-dip/).

There are **2m−1 independent growing motions**
and two neutral ones. The latter shift the
wave in space or rotate it. Which motions
actually grow depends on how we disturb
the wave. These results alone cannot say
which dip first reaches zero in the nonlinear
wave, or how many turns are lost.

## Two copies of the 8π dip

Put two copies of the [one-turn dip](../355-dip/)
on a ring of length 16π. Here are the
[bounds](bands.csv) at damping 1/2. A pure
growing motion has amplitude proportional
to exp(λt).

| Change in minimum lengths to first order | Growth rate λ |
| --- | ---: |
| Opposite changes | .46645330 to .46645522 |
| Equal changes | .46645311 to .46645503 |
| Both unchanged | 7.65·10⁻¹⁵ to 7.66·10⁻¹³ |

The first two intervals overlap. We can
still tell which motion grows faster.
The squared lengths range from A to B and
their energy equation gives a third root
C>B. Put

    F(u,v)=√(u²−uv+v²)−(u+v)/2.

For any such two-cell wave the three rates
solve λ(λ+γ)=y at damping γ>0. The values
of y in table order are

    y_B=F(A,C),    y_C=F(A,B),    y_A=F(B,C).

F decreases in its first argument and
increases in its second. This proves the
first row wins. [Subtracting before rounding](PLAN.md#two-nearby-rates-and-one-very-slow-one)
brings out a factor C−B in the gap between
the first two. Here their rates differ by
between 3.48·10⁻⁸ and 3.49·10⁻⁷. It takes
**1,988,995 to 19,890,049 time units** just
to double the ratio of the two growing
amplitudes in the linear equation.

## Counting the motions

Describe a change in the wave by its radial
and angular parts. Compare these from cell
to cell by taking the Fourier series in the
cell number. There are m possible phase
factors for a shift by one cell. A real
motion can combine a phase with its complex
conjugate.

* The phase +1 means all cells change in
  the same way. [Gallay and Hărăguş,
  Proposition 3.2](https://www-fourier.univ-grenoble-alpes.fr/~gallay/nls-big.pdf#page=16)
  give the one negative eigenvalue and two
  zeros in this case. We use their spatial
  operator with the [change of coordinates
  in the plan](PLAN.md#the-motions-identical-in-every-cell).
* For each other phase a prescribed angular
  derivative fixes the angular change
  uniquely. After completing a square,
  [one scalar equation](PLAN.md#every-other-phase-adds-two)
  gives exactly two negatives and no zeros.
  Each negative contributes one growing
  direction to the damped wave.
* When m is even the phase −1 is available.
  This reverses the change from cell to
  cell. A signed square root changing sign
  at successive minima or successive maxima
  extends the [two-field formula of 373](../373-span/)
  to [both rates](PLAN.md#the-modes-that-alternate)
  in this part.

## A different winner near uniform length

Start at the uniform one-turn cell of length
π√10 with squared arrow length 3/5. Follow
the [nearby family](PLAN.md#a-different-winner-on-longer-rings)
with one turn per cell and small nonzero
variation in length. For each fixed m≥2
the fastest phase follows from the limiting
Fourier comparison. We give no explicit
tolerance on the variation.

| Cells m | Winning positive index ℓ in the limit | Cells before the change repeats |
| ---: | ---: | ---: |
| 2 | 1 | 2 |
| 4 | 3 | 4 |
| 6 | 4 | 3 |
| 9 | 6 | 3 |
| 12 | 8 | 3 |
| 64 | 42 | 32 |

The phase is exp(2πiℓ/m). For every fixed
even m≥4 the alternating motion loses on
this part of the family. These comparisons
leave open which motion wins for more than
two copies of the particular 8π dip.

## After scoring · Why rounding works for all m≥2

The [planned test](PLAN.md#which-phase-wins-near-the-uniform-end)
found one winning positive index for every
m from 2 through 64. It was always the
nearest integer to m√7/4. The following
argument came **after** that test.

Compare adjacent indices k,k+1 in 1,…,m−1.
Set n=2k+1. Call the two square roots in
[criterion (6)](PLAN.md#why-alternation-loses)
a and b in increasing order. Then a<8 and
b²−a²=16n/m². The larger index wins exactly
when a+b<8. Squaring b<8−a gives a<4−n/m².
The right side is positive. Squaring again
gives

    7m²−4n² > 4−n²/m².

Rounding would favor the larger index
exactly when the left side is positive.
The right side is positive since n<2m.
The left side is 0 or 3 modulo four and
can never vanish since √7 is irrational.
If positive it is at least three. For n>m
this beats the right side. For n≤m the
left side is at least 3m² and wins as well.
Thus every adjacent comparison agrees with
rounding, without ties. The rounded index
lies in the allowed range for every m≥2,
including the single choice at m=2. At
m=1 the limit has no growing motion.

For multiples of three the rounded index is
2m/3 while m(2/3−√7/4)<1/2, or equivalently
m<48+18√7. So the three-cell pattern lasts
through **93 cells**. At 96 the winner is
63 and the pattern takes 32 cells to repeat.

## Reproduce

Run `python run.py 376` or
`python -B experiments/376-periods/check.py --details`.
The [driver](periods.py) scans the Fourier
indices and uses integer square roots. The
[checker](check.py) compares the two indices
around the minimum using a quadratic and
bounds the rates by bisection. All forecasts
passed on the [64 counts](counts.csv) and
[13 damping settings](bands.csv). The size
column in the former uses trillionths.
In the latter, the eigenvalue magnitudes,
rates and gaps use units of 10⁻²¹. Times
are rounded outward to whole units.
