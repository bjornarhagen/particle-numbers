# 475 · Why zero needs another camera

[472](../472-ceiling/) recovered
positive counts from three equally
spaced sites on the early clock.
At zero turns the local slope can
reverse sign. We predict **exactly
identical readings on all three
sites** for some zero-turn and
one-turn launches, at every
ceiling N≥10⁶. The profiles may
depend on N and the count. This
would make four minimal for uniform
grids if zero is possible. It does
not address arbitrary placements.

Keep the [equation and readings of
472](../472-ceiling/PLAN.md#what-to-measure),
R=5/2, θ=x/R and t=πR/(4N).
Use θ=0, 2π/3, 4π/3. A common
rotation can be absorbed into the
launch. No camera error is needed.

## Build the two launches from their slopes

Write d=ψ′ for the added angle's
derivative in physical distance.
Each cosine of order l below
corresponds to a sine of the same
order multiplied by R/l in ψ.
Thus the phases are periodic, real
and odd and the added winding is zero.
Set

    A=.249,    a=.0002,     −a≤s,r≤a.

For the zero-turn launch take

    d₀=A D(cos θ) + (2s−2r) cos θ/3 + (s+2r) cos(3θ)/3,
    D(cos θ)=−23 cos θ/27 −25 cos(2θ)/54
               +cos(3θ)/3 −cos(4θ)/54.

For one turn take

    d₁=−.151[.995 cos(3θ)+.005 cos(9θ)].

There is a reason for the shapes.
The polynomial D takes values
−1,1,1 at the cameras. It has
mean zero, stays within those
extrema, and flattens at the
first site. The small ninth harmonic
on the other ring controls the
fourth derivative while keeping
its slope the same at all cameras.
Omitting it would give a fourth
derivative above 1/4 in magnitude
at cos(3θ)=0 by the formula below.

At the cameras the **total** slopes
are

| Launch | 0 | 2π/3 | 4π/3 |
| --- | ---: | ---: | ---: |
| Zero | −A+s | A+r | A+r |
| One | A | A | A |

The leading brightness cannot
see the minus sign. The two knobs
s and r let us correct the smaller
differences in the true readings.

## Check the whole launch

For either d write d₁ˣ,d₂ˣ,d₃ˣ
for its first three spatial
derivatives. After removing exp(iψ)
the real and imaginary parts of
its four derivatives are

| Order | Real | Imaginary |
| ---: | --- | --- |
| 1 | 0 | d |
| 2 | −d² | d₁ˣ |
| 3 | −3d d₁ˣ | d₂ˣ−d³ |
| 4 | d⁴−4d d₂ˣ−3(d₁ˣ)² | d₃ˣ−6d²d₁ˣ |

These identities follow by
differentiation. For the base
profiles at s=r=0, set z=cos(lθ)
with l=1,3 respectively. The
polynomials in z for d are

    A(−4z⁴+36z³−21z²−50z+12)/27,
    −.151(.98z+.02z³).

The derivative of the first is
A(z−1)(z+1/2)(100−16z)/27.
In particular its extrema give
the stated bound. For each order
the squared length in the table
is a real polynomial in z. Odd
spatial derivatives have a factor
sin(lθ) which enters squared.
Predict these strict upper bounds
on the lengths over the **whole**
interval −1≤z≤1:

| Launch | Order 1 | Orders 2 through 4 |
| --- | ---: | ---: |
| Zero base | .2491 | .245 |
| One | .152 | .2499 |

The two exact polynomial certificates
below must both hold. For d₀ also
allow the perturbations. Each change
in d or its first three derivatives
is below .0005 by

    a[4(1/R)ʲ/3+(3/R)ʲ] < .0005,     j=0,…,3.

All four quantities before and
after these changes have magnitude
below .3. For j=0 use the extrema
of D. For j>0 sum the four base
coefficient magnitudes weighted by
the j-th power of spatial frequency.
The first order in the table still
fits 1/4. For the remaining orders
bound the change in length by
summing the absolute changes in
each term. Replacing factors one
at a time costs at most

    .0005 [1+14(.3)+18(.3)²+4(.3)³] < .004,

using the fourth row, which also
dominates rows two and three.
This verifies the required upper
bound of 1/4 throughout the square.

## The match is exact

Let X,Y be J₀−J₁ at the first and
second cameras. The last two sites
give identical readings within
either launch. Reflection sends
each initial field and velocity
to its conjugate. The wave
equation preserves this relation
by uniqueness.

By [472, (2)](../472-ceiling/PLAN.md#even-a-full-picture)
for each slope p with |p|≤1,

    |J−[1−2t+(17/16−p²)t²]| < 10t³.

Put B=(πR/4)². At each camera
the difference scaled by N²
therefore lies within 160/N of
B(A²−p₀²), with p₀ the zero-turn
slope. On s=−a,+a the first
center is negative, positive
respectively. On r=−a,+a the
second center is positive, negative.
Since

    B(2Aa−a²)−160/10⁶ > .00022,

these signs hold for the true wave.

The pair (−X,Y) is continuous in
s,r by the bounded-force comparison
in [456](../456-ripple/). It has
positive first component at the
left edge and negative at the
right, positive second component
at the bottom and negative at
the top. Thus [468's rectangle
argument](../468-grid/PLAN.md#why-both-differences-vanish-somewhere)
gives a common zero. Indeed if no
zero existed, a sufficiently fine
subdivision would put the image
of each cell in an open half-plane
through the origin. Its boundary
would have zero total change in
angle. Summing cancels internal
edges, yet the four edge signs
force a full turn on the outer
boundary. This is impossible.
Hence all three true readings
agree at an interior point.

As a control, look also at θ=π.
The total slopes there are A/27−s
and .551. We predict a brightness
difference exceeding 1.16/N²
there, uniformly over the square.
The construction targets the three
cameras only. Four equally spaced
sites suffice for all allowed
launches by 472. The two-site
failure of 472 also covers one site.

## Checks before scoring

In `tests.csv` use n=0,1 then
j=1,…,4. Give eight rows

    n,j,degree,grid,peak,limit

Use the squared lengths of the
base profiles in the derivative
table. Give their polynomial
degree in z, the smallest index
i=0,…,256 attaining the largest
value on the mesh z=−1+i/128,
that value rounded **up** in
units of 10⁻¹² and the square
of the stated upper limit in the
same units. Use exact unrounded
comparisons. Predict the global
bounds above. Additionally predict
the gridded **lengths** for the
zero base exceed .17 in orders
two and three and .20 in order
four. For one turn predict order
four above .24. Check the fourth
order failure with no ninth
harmonic as well.

The driver will use ordinary
polynomials for all four squared
lengths. Convert to Bernstein
coefficients on [−1,1] and bisect
the interval eight times, taking
pairwise averages at each split.
All control coefficients must lie
below the stated squared limit.
Indeed in degree h on [0,1] the
basis consists of

    binom(h,r) xʳ (1−x)^(h−r),     r=0,…,h.

These are nonnegative and sum
to one. The coefficients of xʲ
are binom(r,j)/binom(h,j) for
r≥j and zero elsewhere by the
binomial identity. Under x↦x/2
the r-th coefficient is the
average of the first r+1 old
coefficients with weights
binom(r,j)/2ʳ, by substitution.
Reflect to split the other half.

The checker will build the same
squared lengths as finite Fourier
series using the product rule for
exp(iψ). Write them in cosines,
equivalently as sums of Chebyshev
polynomials Tₕ(z)=cos(h arccos z).
Their degree is the last nonzero
frequency in lθ. For coefficients
bₕ the absolute second derivative
is bounded by

    M=Σ |bₕ| h⁴.

Indeed Tₕ′=h sin(hy)/sin y at
z=cos y, and the quotient is a
sum of h cosines of frequencies
below h by the geometric series.
Hence |Tₕ′|≤h² and a second
differentiation gives |Tₕ″|≤h⁴,
including endpoints by continuity.
On a uniform mesh of 8192 intervals
in z the maximum can exceed the
mesh maximum by at most
M(1/8192)²/2, using the nearest
point to an interior maximum.
This must certify the bounds too.

In `controls.csv` use N=10⁶, 2·10⁶,
10⁸ in order, three rows

    N,negative,positive,opposite

Give the upper bound on the
negative edge values, the lower
bound on the positive ones and
the lower bound at π. Use the
centers with error 160/N, in the
N² scale. Round outwards in units
of 10⁻¹². Predict negative below
−.00022, positive above .00022,
opposite above 1.16.

Use Machin's formula versus π
from the arctangents of 1/2 and
1/3. Check scalar guards, signs
and rounding by rational bounds.
Use standalone standard Python.
Keep all misses, leave uncertainty
or disagreements open, compare
every row by default and report
additional details under `--details`.
