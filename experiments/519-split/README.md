# 519 · A third peak locates a missed or extra count

**Save a reading one third of the way through
the wait in [515](../515-stride/).** This lets
one camera recover the original count, tell
whether the local counter missed or duplicated
one increment, and tell which part of the wait
was affected. It also detects an error-free
counter.

Keep the square-root wait, the same quarter-lap
marker and the error allowance 1/n^(3/2)
for every n≥10⁷. The camera must still
observe continuously from launch. These
assumptions matter.

* The camera correctly identifies the first
  peak below the mark and saves the next
  peak b₀. All three heights are measured
  maxima of genuine swings in order.
* At most one counting error occurs **after**
  b₀. Its sign is unknown. The exact location
  within the affected part is left open.
* Both detector and reader use the identical
  stored b₀ to compute the wait. No return
  index or counter value is transmitted.

## Read the ratio

From b₀ choose m=floor(20√[π/(1−b₀/F)]).
Save b₁ after q=floor(m/3) increments and
b₂ another m−q increments later. Write
xᵢ=−2 log(bᵢ/F) using the exact mark F.
The two drops in log height estimate the
elapsed time in each part. Their ratio tells
how the actual returns were divided, even
before we know the starting count.

    L=m(x₁−x₀)/(x₂−x₀)−q.

The error in 3L relative to one of these
integers is below .0039.

| Round 3L | Error | Actual total w |
| ---: | --- | ---: |
| −2 | Extra increment in first part | m−1 |
| −1 | Missed increment in second part | m+1 |
| 0 | None | m |
| 1 | Extra increment in second part | m−1 |
| 2 | Missed increment in first part | m+1 |

With this w compute r=π w/(x₂−x₀).
Use x₀,r in [the two cuts of 515](../515-stride/PLAN.md#prediction).
A missed increment in the first part makes
its share of the total larger. A duplicate
in the second part also increases the share.
Choosing one third makes the first effect
roughly twice the second.

## Bound the reading error

Use [the plan's notation](PLAN.md#prediction).
The true return counts are a=q+e₁ and
w−a=m−q+e₂. Write k=n/R, R=5/2, T=πR/2,
F=exp(−T/2) and K=4·10⁶. From the [second
low bound](../515-stride/README.md#find-the-second-low-return)
at γ=1/2,

    19.8√k < m < 40.5√k,   m>39600.

The actual wait has |w−m|≤1, so

    19.79√k < w < 40.51√k.                                   (3)

Let t₀,t₁,t₂ be the true phase centers of
the selected returns, and τ=t₂−t₀. With
phase z(t)=kt+Δ(t) we have |Δ′|,|Δ″|≤.25.
Thus

    τ ≤ πw/(k−.25) ≤ V/√k,   V=40.51π/(1−.25/K).

The last swing ends by T+6.286/K+V/√K+2/K<4.
So the log estimate of 515 applies to all
three peaks. Write η=3.78/(k√k). Then

    |xᵢ−(tᵢ−T)| < η,    x₂−x₀ > 3.14w/k.                     (4)

The latter follows from τ≥πw/(k+.25)
and (3). These bounds also hold for other
positive integer waits meeting (3), with
the same choice of b₀.

### Locate the increment

Put λ=a/w. Then z(t₁) is exactly the
fraction λ between z(t₀) and z(t₂). Linear
interpolation of z at t₀+λτ costs at most
τ²/32 since |z″|≤.25. Dividing by the
minimum phase speed gives

    |t₁−t₀−λτ| ≤ τ²/[32(k−.25)].

In x₁−(1−λ)x₀−λx₂ the measurement errors
cost at most 2η. From (4),

    |L−(mλ−q)|
      ≤ (m/w) [7.56/√k+τ²/(32(1−.25/k))]/3.14
      < .001245.

Use m/w≤1+1/39599 and the bound on τ.
The exact offset before measurement is

    mλ−q = (m/w)[(1−q/m)e₁−(q/m)e₂].

Replacing m/w by 1 and q/m by 1/3 costs
at most 2/39599 since |e₁|+|e₂|≤1.
Thus |L−(2e₁−e₂)/3|<.0013 as predicted.

### Recover the starting count

With w known, [515's spacing argument](../515-stride/README.md#recover-spacing-and-phase)
now bounds the frequency error by

    |r−k−Δ′(T)|
      < 7.56(1+.25/K)/(19.79·3.14)
        + (6.286/K+V/(2√K))/4 < .132.

The first term uses (4) to compare r with
πw/τ. The second bounds the change in slope
from T to its average over [t₀,t₂]. If
the first saved peak is number j, the phase
bound is unchanged,

    |rx₀+π(n/2−j)+Δ(T)| < .002.

This proves that 515's cuts still recover n.
Using the nominal m when |m−w|=1 instead
changes Rr by Rr/w. The resulting estimate
misses n by at least

    (n−.955)/w−.955 > 122

by (3) and k≥K. In particular the first cut
would exclude n.

## What happens at half the wait?

At q=floor(m/2) the same proof gives
|L−(e₁−e₂)/2|<.0013. If only missed
increments are possible, round 2L. A
positive result identifies the first part
and a negative one the second. Knowing
instead that only duplicates are possible
reverses the two choices.

With unknown direction, [all 16 constructed
controls](controls.csv) realize exact overlaps
in L. For example, at ten million turns,
one extra increment in the first part or
one missed in the second can both give
L=−.5. The plan sets the middle log height
by interpolation so the equality holds
exactly. Each triple is admissible, using
less than .023 of the available error.
Their other heights can differ. This control
shows failure of the ratio alone.

## Verification

[All 400 tests](tests.csv) recovered the
starting count and both net errors. The
largest observed distance from the predicted
value of L was below .00108. Using m despite
a counting error missed by at least 196
turns. The examples start at ten million,
ten million plus one, and Fibonacci counts
102,334,155 and 1,134,903,170.

The [plan](PLAN.md#constructed-reports)
specifies the constructed reports, units
and ordering. The two programs follow
[515's numerical checks](../515-stride/README.md#verification).
The checker brackets each true phase center
and bounds the peak height in that bracket.
The three measurements fit the sensor
budget, realized by continuous errors as in
515. Both routes guard rounding, using
115 decimal digits or a 390-bit binary
grid. The tested outer log gaps exceed 10⁻⁴
and m≤4·10⁶. The extra ratio and scaling by
10⁹ fit the same 10⁻⁵⁵ guard. The first
driver run stopped at a control assertion.
The calculation there used x₂ in place of
x₂−x₀. The corrected driver and the
independent checker now agree on every row.

    python run.py 519
    python -B experiments/519-split/check.py --details
