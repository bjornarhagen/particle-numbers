# 580 · What breaks when the launch is uncertain?

**The old bit gets the ordering right
on all 132 pairs but makes nine wrong
decisions with one fixed threshold.**
Even refitting every coefficient cannot
give a single affine threshold on the
three normalized measurements. Five
observations from just the two endpoint
times suffice to show why.

One piece of information was left out
of that test. **Charge already tells
us which probe strength was used.**
Allowing this information changes the
answer on the same data.

## Transferring the calibrated rule

Use the six settings of [568](../568-shared/).
The first phase pulse has shift a/8.
The signs of the pulses are +1 and
ρ=±1, so the target product equals ρ.
The probe amplitude is 1/n. For each
setting and product use 22 release
times q from 12.875 to 15.5, spaced
1/8 apart. The two signs of each pair
use exactly the same q and setting.

At time t=16 let E,P,Q be the detector
energy, momentum and charge, e its
energy density, and

    A=E/|Q|,   B=P/|Q|,   K=(∫s e ds − tP)/|Q|.

These are unchanged from the instant
of release by [573](../573-centroid/).
Use the [579 score](../579-moment/README.md#a-different-bit-from-a-change-of-origin)

    S=K−3A+9.68B+6.6026.

Report matching signs if S>0 and
opposite signs otherwise. The first
launch below is the calibration case.
The last column counts pairs ordered
S₊>S₋, even if the absolute decision
was wrong. Each count is out of 22.

| n | a | Pulse heights | Correct + | Correct − | Ordered |
| ---: | ---: | --- | ---: | ---: | ---: |
| 30 | −5 | .68,.71 | 22 | 22 | 22 |
| 30 | 0 | .73,.66 | 22 | 22 | 22 |
| 30 | 3 | .66,.73 | 22 | 15 | 22 |
| 54 | −5 | .68,.71 | 20 | 22 | 22 |
| 54 | 0 | .73,.66 | 22 | 22 | 22 |
| 54 | 3 | .66,.73 | 22 | 22 | 22 |

At q=15.5 with n=30,a=3 the opposite
signs give S≈.003464. At the same q
with n=30,a=−5 the matching signs
give S≈.003069. A single threshold on
S cannot get both right. Even within
n=54 the opposite score at a=3,q=15.5
is about −.001227, above the matching
score −.005570 at a=−5,q=12.875.
The problem is how the scores move
between launches.

## A counterexample to every shifted origin

Changing space and clock origins forms
K+cA+dB. Ask the broader question of
whether **any** affine rule on (A,B,K)
works with all launches and times mixed.
Here are just five observations in the
[first control](controls.csv). Row numbers
start at 1 after the [test header](tests.csv).
Use the column for the indicated product.

| Row | Product | n | a | q | Weight on its side |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 132 | + | 54 | 3 | 15.5 | .24421283 |
| 1 | − | 30 | −5 | 12.875 | .56008471 |
| 67 | + | 54 | −5 | 12.875 | .65072851 |
| 66 | − | 30 | 3 | 15.5 | .43991529 |
| 88 | + | 54 | −5 | 15.5 | .10505866 |

The line segment between the two
opposite-sign observations pierces
the triangle of matching observations.
The weights above, rounded for display,
give the same weighted mean on each
side. The exact calculation uses
rational weights. Every affine score
is preserved under weighted averaging.
At the intersection it would have to
be on both sides of the threshold.

The intersection persists even if
each A,B,K coordinate of each point
changes independently by .0000211694.
This proves the obstruction on the
numerical table and its surrounding
box. Extending the claim to the
continuous wave requires bounds on
those five observations. Agreement
of solvers alone does not give them.

The only failed separation among
[68 tests](controls.csv) was this one.
When grouped by any fixed n, shift,
launch or q, every group separately
admitted an affine rule. These are
group-specific fits. There was even a
common projection ordering every pair
strictly, as S itself demonstrates.
The smallest S₊−S₋ was .003350948484.
This assumes access to the pair or a
separate calibration for the setting
and time. A lone score without that
context still faces the overlap above.

## Putting charge back in

The measured charge is
Q=−√5 J₁₆/n² with
J₁₆=16 (32 choose 16)/4¹⁶. Thus knowing
the exact charge already distinguishes
the two n values. The pooled failure
applies to the normalized triple alone.

**Exploratory fit after the main test.**
Keep one common direction but allow a
threshold per n. We tried K−cA+dB
for c=1.50,…,4.00 and d=9.25,…,10.50
at .01 steps. Maximize the smaller of
the two within-n gaps, minimum matching
minus maximum opposite. A winner was

    W=K−2.43A+10.12B.

| n | min W₊ | max W₋ | Report matching above |
| ---: | ---: | ---: | ---: |
| 30 | −6.181119501443 | −6.183726632119 | −6.1824 |
| 54 | −6.186762265429 | −6.188994846298 | −6.1879 |

The smaller margin from either threshold
exceeds .00109, enough for .00008 of
independent error in each coordinate
since 13.55·.00008=.001084. Assume
the correct n and accurate thresholds.

On these two settings only, the two
thresholds can equivalently be written
as one affine function of |Q|. This
adds |Q| to the three normalized inputs.
No new field integral is needed. The
fit reuses the same data. See [583](../583-offset/)
for a transfer test.

To reproduce the search with integer
scores in units of 10⁻¹², run this
from the study folder.

```python
import csv

with open("tests.csv", newline="") as f:
    reader = csv.reader(f)
    next(reader)
    data = [tuple(map(int, row)) for row in reader]
groups = [[r for r in data if r[0] == n] for n in (30, 54)]

def ranges(c, d):
    def value(a, b, k):
        return 100*k-c*a+d*b
    return [(min(value(*r[5:8]) for r in group),
             max(value(*r[8:11]) for r in group)) for group in groups]

def gap(c, d):
    return min(x-y for x, y in ranges(c, d))

assert gap(243, 1012) == max(gap(i, j) for i in range(150, 401)
                            for j in range(925, 1051))
print(ranges(243, 1012))
```

## How to verify a success or obstruction

Write X=(A,B,K) in the integer units
of [tests.csv](tests.csv). For an
ordinary threshold use one vector
per measurement,

    z = ρ (X,1).

Here ρ is +1 for matching signs and
−1 otherwise. A strict classifier is
a vector p with p·z>0 for every z.
A rule with ties assigned to one sign
can also be made strict on a finite
set by shifting its threshold slightly.

For paired ordering instead use the
three-dimensional vectors

    z = X₊−X₋.

The same test now means there is
one direction such that p·X₊>p·X₋
for every matched pair. It permits a
different threshold for every pair.
Its failure rules out even that extra
freedom, if the direction and which
side means matching must stay fixed.

For **either** question a positive
combination of a few z vectors giving
zero proves impossibility. Taking the
dot product with a proposed p would
give a positive number on the left
and zero on the right. With the extra
constant coordinate the positive and
negative groups must have the same
total weight. Divide each by that
total. This gives two weighted means
of X that agree, one from each sign.
This need not make any two individual
X values equal.

### Finding the small set

The [driver](origins.py) centers X at
(2.36,−2.12,21) in physical units for
the ordinary test, scales the A and
B differences by 100, and gives the
constant coordinate the same integer
scale as K. For paired ordering it
just scales the first two coordinates.
These are invertible linear maps on
the z vectors, so neither answer changes.

Start with one z. Maintain an affinely
independent set and the closest point
p to zero inside its convex hull, with
all weights positive. If p=0, this is
the desired obstruction. Otherwise, if
all p·z are positive, return a separator.

If neither condition holds, add a vector
z minimizing p·z. Every point in the old
affine span has dot product ‖p‖² with p
by orthogonality. The new point has dot
product at most zero. It is outside
the span. Moving even a short distance
toward it decreases the norm. The new
closest point must therefore use it.
Enumerate the faces containing that
point and project zero onto each affine
span. Keep projections with strictly
positive weights and take the nearest.
This uses Gram matrices, integer
determinants and rational comparisons.

The distance decreases strictly and
there are only finitely many subsets,
so this search terminates. It produces
at most five vectors in dimension four
and four in dimension three. The driver
tries several starts to find robust
witnesses. For a separator it also
tries rounding the direction and
recentering the threshold. The [checker](check.py)
does not use this search. It directly
tests every stored separator, or solves
for positive weights summing to one by
exact rational elimination.

### Robustness

Allow every original coordinate to move
independently by at most δ displayed
units. For a separator with coefficients
u,v,w the score error is bounded by
δ(|u|+|v|+|w|). Double this for the
paired difference.

For a full set of five or four witness
rows respectively, delete one row in
each possible way. The determinants of
the resulting square matrices, with
alternating signs, give combination
weights by cofactor expansion. Since
these weights are all strictly of one
sign, it suffices to preserve the sign
of every determinant.

For the ordinary test factor out the
known signs. Subtract one of the four
remaining observations from each other
one and expand on the constant column.
This gives a 3×3 determinant of
differences. In the paired test we
already have such a determinant. Call
its matrix M, and set h=2δ. Each entry
changes by at most h. Expanding by
degree in the errors, the determinant
changes by at most

    h Σ |cofactorᵢⱼ(M)| + 2h² Σ |Mᵢⱼ| + 6h³.

The first term uses the derivatives
of the determinant. Each original entry
occurs twice in the quadratic terms.
There are six cubic products. The
driver seeks δ by integer bisection.
The checker instead tests all 512
corners of this matrix box. Every
determinant is affine in each entry
separately, so those checks cover
the entire box.

## Reproduction

Both [573 solvers](../573-centroid/)
used 128 and 256 steps per unit.
At both endpoint releases for each
launch and sign we propagated a free
branch to 16. Changes in the three
measurements stayed below 10⁻⁶.
Energy, charge and edge checks passed.
The largest difference from the saved
table was below 2.50·10⁻⁷ on the
coarse finite difference grid and
1.54·10⁻⁸ on the fine grid. The
independent replay agreed on every
fixed decision and ordering. All
[forecasts](PLAN.md) held.

Columns and units for the two tables
are in the [plan](PLAN.md). Signed row
numbers in the obstruction denote
products, not negative measurements.
A fitted classifier's constant term
acts on the displayed integer values.
Each reported radius is sufficient
for its own row, with no optimality
claim.

    python run.py 580
    python -B experiments/580-origins/check.py --details
