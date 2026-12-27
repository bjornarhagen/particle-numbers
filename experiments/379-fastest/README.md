# 379 · Which pattern wins on any number of 8π cells?

**On any even number of copies of the 8π
dip, alternation wins.** As one dip fills
in, the next deepens. On an odd number of
copies, exact alternation cannot close the
ring. For odd sizes from three on, the two
closest available phases tie for first place.

For example take **six** cells. A change
that repeats every three cells won on the
near-uniform waves of [376](../376-periods/).
With the much deeper [8π dip](../355-dip/)
that three-cell pattern comes second.
It is still the fastest pattern on a ring
with just three of these dips. Its growth
rate stays exactly the same when we double
the ring. Doubling makes the faster
alternating motion available.

We compare the growing solutions of the
linear damped wave, with any fixed positive
damping. A growing direction needs a nonzero
starting amplitude to be seen. These rates
alone do not tell us which dip reaches zero
first or how many turns a nonlinear wave
loses.

## The difference between first and second

Write m for the cell count. A phase index ℓ
means the complex amplitude of the change
relative to the base wave gains the factor
exp(2πiℓ/m) per cell. Opposite angles combine
to give real motions. Alternation means ℓ=m/2.

Leave out alternation and take the best
remaining motion. Its smallest index is
(m−1)/2 on odd rings and m/2−1 on even
rings. For m≥3 its conjugate also wins
this comparison. Together the two phases
give a two-dimensional real space.

Let Δ_m be the difference in **spatial**
eigenvalues from alternation to this motion.
On odd rings we use the same alternating
reference from the doubled ring. [Study
376](../376-periods/) gives

    4.99·10⁻⁸ < Δ₂ < 5·10⁻⁷.

| Cells m | Smallest index after excluding alternation | Cells before the change repeats | Bounds on Δ_m/Δ₂ |
| ---: | ---: | ---: | ---: |
| 2 | 0 | 1 | 1 |
| 3 | 1 | 3 | .06281 to .44219 |
| 4 | 1 | 4 | .12563 to .99492 |
| 6 | 2 | 3 | .06281 to .44219 |
| 21 | 10 | 21 | .00140 to .00903 |
| 40 | 19 | 40 | .00154 to .00995 |
| 128 | 63 | 128 | .000151 to .000972 |

The [upper bound](gaps.csv) first fell below
1% at **21 odd cells** and **40 even cells**.
The true difference could cross earlier.
For odd m, Δ_m=Δ_(2m) exactly. For even
m, doubling the ring strictly reduces the
difference.

The spatial eigenvalue for alternation is
−y, with .450806008≤y≤.450807400. To get
the difference in growth rates at damping
γ use

    2Δ_m / [√(γ²+4y)+√(γ²+4(y−Δ_m))].

Both differences are bounded above and
below by positive constants times 1/m².
Even when alternation wins, a long ring
can have other motions growing almost as
fast.

## Why the shape matters

The [alternating direction P](../376-periods/PLAN.md#the-modes-that-alternate)
never vanishes. At each point resolve a
change along P and perpendicular to it.
This turns the energy after subtracting the
alternating eigenvalue into a square plus
the energy of one scalar function. That
scalar function measures the perpendicular
change. Its operator L depends on both the
length of the wave and how fast P rotates.

For any cell as in 376 and fixed even m,
alternation is fastest, allowing ties,
exactly when the scalar energy is nonnegative
with phase factor exp(2πi/m) across a cell.
The [test over all even repetitions](PLAN.md#an-exact-criterion-for-general-cells)
uses periodic scalar functions. If one of
these gives negative energy, every sufficiently
long even ring that closes the wave has a
faster motion.

For the 8π dip the [strict estimate](PLAN.md#a-positive-test-function)
uses the positive function C−|Q|², where C
is the third root in the stationary equation.
It leaves enough room to separate the
closest phases from all the others. If
ν is the angular distance from alternation,
the [two bounds](PLAN.md#which-phase-comes-next)
for the lowest spatial eigenvalue difference
in that phase are

    2.48 sin²(ν/2) ≤ J Δ ≤ ν²,
    J = (∫ |P|²)(∫ 1/|P|²)

with both integrals over one cell. Comparing
with ν=π removes the unknown common factor J
and gives the table above.

## Reproduce

Run `python run.py 379` or
`python -B experiments/379-fastest/check.py --details`.
The [driver](fastest.py) checks polynomial
coefficients and scans all available phases.
The [checker](check.py) uses a substitution
grid and compares the nearest and next
angles. All forecasts passed. The [parameter
brackets](criteria.csv) use billionths. The
[128 gap rows](gaps.csv) use trillionths for
the bounds on J Δ_m and Δ_m/Δ₂.
