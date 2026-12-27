# 521 · Which third peaks can hide a counting mistake?

**Splitting halfway can fail even with only
one counting error. Splitting at one third
works for that case, but can fail with one
error in each part.** Splitting at one fifth
works with up to two errors in total. These
answers hold for every count from ten million
on the positive side. On the negative side
the entire triple of heights can coincide at
arbitrarily large distinct counts.

Use [519's three measured peak heights](../519-split/).
An error of +1 means a missed increment, so
the camera waits one more return. An error
of −1 means a duplicated increment. All
peaks are genuine. A counter error changes
which peak is stored. Continuous additive
brightness errors of size n^(−3/2) are allowed.

## Exact examples of the same three reports

| Split | Errors | Count | Other errors | Other count |
| --- | --- | ---: | --- | ---: |
| Half | −1, 0 | 167771136 | 0, +1 | 167773184 |
| Third | −1, −1 | 377484288 | 0, +1 | 377488896 |
| One return first | 0, 0 | 41943040 | 0, +1 | 41943552 |

These use unperturbed launches. Both
measurements in each row can report the
exact same three numbers within the allowed
noise. The actual peaks may differ. For
example the half split can give, rounded,

    .14036691612307, .14009802545161, .13982964660147.

The first height always determines the
same nominal wait on both launches. No
reader using only these three reports can
distinguish the two counts.

## Criterion for any fixed fraction

For a known fraction 0<α<1 and any known
nonempty set of allowed errors (u,v) with
|u|,|v|≤2, compute the numbers

    s(u,v)=u−α(u+v).

**Recovery for every sufficiently large count
is possible exactly when these numbers are
all distinct.** The same condition suffices
to identify both counting errors. A positive
total on the first part changes the ratio
in one direction. A positive total on the
second changes it in the opposite direction.
At some splits the changes coincide.

Write a rational fraction as a/b in lowest
terms. Ties occur exactly when two patterns
differ by a nonzero integer multiple of
(a,b−a). This follows by rearranging
(b−a)(u−u′)=a(v−v′) and using coprimality.

| Allowed errors | All fractions where the count can be hidden |
| --- | --- |
| One total, either sign | 1/2 |
| One in each part, either sign | 1/3, 1/2, 2/3 |
| Two total, either sign | 1/4, 1/3, 1/2, 2/3, 3/4 |
| Two in each part, either sign | a/b with a≤4 and b−a≤4 |

Indeed a difference between two allowed
patterns can use twice the total budget
or twice each separate budget. Conversely
every integer vector in that doubled range
is a difference. For a total budget divide
its unit steps into two groups of allowed
size and negate the second. For separate
budgets split each coordinate independently.
An irrational fraction has no tie. Its
required count floor can still be large if
two of its s values are close.

## How to recover the count

Use [the nominal wait m](PLAN.md) from the
stored b₀. Put q=floor(αm) and

    xᵢ=−2 log(bᵢ/F),
    L=m(x₁−x₀)/(x₂−x₀)−q.

Pick the pattern with s closest to L. With
g=u+v put w=m+g and r=πw/(x₂−x₀).
Apply [515's cuts](../515-stride/PLAN.md#prediction)
with x=x₀ and this r.

Let G be the smallest difference in absolute
value between two s values, infinite for one
allowed pattern. When G>0 a sufficient count
floor is max(10⁷,110/G²). Require positive
actual waits as in [the plan](PLAN.md).
To allow every pattern, a sufficient extra
condition is min(α,1−α)m≥3. For all fractions
in [the tests](tests.csv) G is at least .1
when positive and both waits are positive
already at n≥10⁷.

### Error in the ratio

Use k=n/R, R=5/2, K=4·10⁶. The
[515 estimates](../515-stride/README.md#bound-the-extra-wait)
give 19.8√k<m<40.5√k. Thus
19.79√k<w<40.51√k. If τ=t₂−t₀
is the time between the two outer phase
centers, then

    τ≤H/√k,    H=40.51π/(1−.25/K)<128.

The final swing ends before
T+H/√K+8.286/K<4. Thus each xᵢ differs
from tᵢ−T by at most 3.78/k^(3/2).
As in 515,

    k(x₂−x₀)/w ≥ π/(1+.25/K)−7.56/(19.79 K)>3.14.

Put a=q+u. The phase advances from t₀ to
t₁ by the fraction a/w of its full advance.
The linear interpolation error for phase is
at most τ²/32 since its second derivative is
bounded by .25. Dividing by the minimum
phase speed k−.25 bounds the corresponding
time discrepancy. The errors in the measured
times add at most 7.56/k^(3/2), using the
convex combination of the outer errors. Thus

    √k |L−(ma/w−q)| ≤ (m/w) [7.56+H²/(32√k(1−.25/K))]/3.14.

If η=αm−q then

    ma/w−q−s = g(η−s)/w.

Use |g|≤4, |s|≤2 and m/w≤1+4/w.
Together these give **|L−s|<3.3/√k**.
At the stated floor this is less than G/2
since 6.6²R<110. With the correct w the
[515 argument](../515-stride/README.md#recover-spacing-and-phase)
still bounds the frequency error by

    7.56 (1+.25/K)/(19.79·3.14)+(6.286/K+H/(2√K))/4 < .132.

The phase error bound .002 therefore remains
valid and both cuts recover n. The argument
does not estimate either actual wait from
its height in isolation.

## How to construct the same three reports

In a tie the totals g must differ, since
the same total and s would determine u,v.
Take the two counts and reports from
[the plan](PLAN.md#identical-triples-on-different-counts),
so k=k₀(1+g/m) and the integer q=αm is
the same for both. Because b₀/F=1−π/k₀
the wait before the floor equals m exactly.

For the unperturbed launch the relevant
phase centers are at T+y, where

    y = π(2+j)/k,    j=0,q+u,m+g.

Compare y with the target offsets
π/k₀ times 2,2+q+s,2+m. At the middle
peak the identity q+u=q(1+g/m)+s cancels
the large part of the difference. The three
absolute discrepancies in time are

    π |g|/(km) times 2, |2+s|, 2.

In the q=1 control replace the middle factor
by 3, since the first wait is unchanged.
The total in that control can be zero or one.
All the needed swings end by
T+400π(1+3/m)/(m−4)<4. Each launch is
even and the peak at index n/2 lies strictly
above F by [510's refined bound](../510-quarter/README.md#a-smaller-error-through-time-four).
Earlier peaks are high too. The true peak
at n/2+1 is below F since
exp(−π/(2k))(1+2/k²)<1. Keep these peaks
unchanged. The three prescribed reports are
for later peaks, beginning at n/2+2.

Damping changes by at most F/2 times the
time discrepancy. The linear approximation
in b₀ costs at most Fπ²/(2k₀²). Add 2F/k²
for the possible displacement of each true
peak from its center damping. Since
√k/m<1.001/20 and |g|·|2+s|≤16, an upper
bound after multiplication by n^(3/2) is

    .141·3.96 [16π·1.001/40 + (π²·1.001⁴/2+2)/2000] < .71.

Use constant offsets during these measurements
joined continuously at low brightness as in
515. This works for arbitrarily large m.

## Verification

All predictions passed. Among 124 split and
error-set combinations, 104 give recovery
and 20 admit ties. [The examples](controls.csv)
include all 100 colliding pairs in the full
square over the 31 fractions tested, plus
the q=1 control. The largest cost rounded
up was .557680814.

[The driver](alias.py) enumerates equal s
values, then uses offsets relative to T.
[The checker](check.py) enumerates primitive
differences and their multiples, then uses
absolute center times. The [table fields](PLAN.md#checks-before-calculation)
store heights rounded down in 10⁻³⁰ and
costs rounded up in 10⁻⁹. The argument uses
unrounded heights.

The two π evaluations use different pairs of
arctangent series. The exponential calculations
use direct and reciprocal series on grids of
step 10⁻⁹⁵ and 2⁻³³⁰. Tails are below one
grid unit by the alternating estimates or
2¹²²/121! for the exponential. Even allowing
10⁵ grid units for rounding and propagation
through the series, the counts below 5×10⁹
in these tables leave arithmetic errors below
the 10⁻⁶⁰ guards after scaling. Square roots
use integer bracketing.

Run with standard Python in this folder.

    python3 -B alias.py
    python3 -B check.py --details
