# 392 · Will two dips still move together?

**Both dips can start getting deeper, then
one turns around.** In the nonlinear wave
we can predict when it reverses and when it
returns to its original depth. At damping
1/2 the time between these events tends to
about **2.144** as the launch shrinks.

With a smaller imbalance we can predict
the final winding. Both turns survive if
the shared growing motion points outward.
Both are eventually gone if it points
inward.

## Two launches just across the threshold

Take two copies of the [8π dip](../355-dip/)
on a ring of length 16π. Each dip has a
shortest arrow of length a, about .199627.
Add two of the [growing motions of 376](../376-periods/),
including their velocities. Normalize each
motion to increase the first minimum by one
per unit amplitude, to first order.

* The shared motion changes both minima
  identically. Give it amplitude −ε.
* The alternating motion increases one
  minimum and decreases the other. Give it
  amplitude ε^q, with q=1+j/2²⁴.

Use damping 1/2 and sufficiently small
positive ε. The [launch table](launches.csv)
puts the change between **j=6 and j=7**.

At j=6 both dips deepen at first. The first
dip then reverses and returns through a.
The return time is

    H log(1/ε) + o(1),      2.078418 < H < 2.078436.

The other dip keeps deepening through our
small departure, when the two growing terms
reach a fixed small total size. Both turns
are still present then. We leave the later
turn count open for this launch.

At j=7 the alternating part is small enough
to guarantee a zero and **final winding 0**.
Changing just the shared amplitude to +ε
gives **winding 2 forever**, with no zero.
The first zero for the inward sign occurs
at log(1/ε)/λ up to a bounded error, with
λ the shared growth rate. We have no
numerical bound on this error or on how
small ε must be.

## How small must the imbalance be?

Call the faster alternating rate Λ. The
power that separates the two behaviors is
p=Λ/λ, very slightly larger than one.
At damping 1/2 the [bounds](rates.csv) give

    1.000000368880 < p < 1.000000368885.

The reversal law applies to the pure launches
above whenever 1<q<p. If q>p the permanent
count rule applies. Here is the more general
test. Extract the two growing amplitudes c
and b by [projecting both shape and velocity](PLAN.md#data-and-predictions).
Set ε=|c|>0. Allow the entire change in the
state to have norm at most a fixed multiple
of ε, with any fixed damping γ>0.

| Alternating amplitude b | Prediction as ε tends to zero |
| --- | --- |
| At most κ ε^p in magnitude, for some sufficiently small fixed κ>0 | Final count 2 for c>0 and 0 for c<0 |
| Magnitude divided by ε^p tends to infinity | One minimum longer and one shorter than a at departure |

For a finite limiting ratio b/ε^p and fixed
sign of c, the time shift log(1/ε)/λ gives
a [common nonlinear motion](PLAN.md#when-the-two-launch-coefficients-compete)
on each fixed time window. At ratio zero it
is exactly a repeated copy of one of the
[two one-cell motions](../366-escape/PLAN.md#two-limiting-motions-with-a-common-clock).
Both end near stable shapes, so the outcomes
persist for sufficiently small ratios. We
do not know a sharp boundary for final winding.

## Why the reversal comes first

The ratio of the two linear contributions
in magnitude grows at rate d=Λ−λ. The
velocities at the first minimum balance
when this ratio reaches λ/Λ. The changes
in length balance later, at ratio one.
The [nonlinear error estimate](PLAN.md#a-reversal-before-the-dips-separate)
controls both balances and shows that the
errors in the two predicted times tend to
zero. The limiting time between them is

    log(Λ/λ)/d = ∫₀¹ dx/(λ+d x).

Even for very close rates this stays between
1/Λ and 1/λ. At damping 1/2 it lies between
2.143830 and 2.143837. In contrast, halving
both launch amplitudes multiplies the ratio
|b|/ε^p by just 2^(p−1). It takes between
2,710,876 and 2,710,908 halvings to double it.

## Reproduce

Run `python run.py 392` or
`python -B experiments/392-crossover/check.py --details`.
The [driver](crossover.py) uses arithmetic
and geometric means to recover the small
difference C−B between stationary roots.
The [checker](check.py) works with squared
means and verifies adjacent grid points.
All forecasts passed on 13 damping values
and 130 launch settings.

Column suffixes give decimal places. In
`launches.csv`, H multiplies log(1/ε) and
J compares this time to log(1/ε)/λ. Code
1 predicts the return through a. For code
0 the times are linear extrapolations only.
The tables check bounds used by the proof.
They contain no simulated wave trajectories.
