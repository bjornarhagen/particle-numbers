# 514 · Is there a limiting noise budget at a quarter lap?

Use [510's single camera](../510-quarter/) with
its two reported heights, gates, marker, launch
and continuous errors at most e/n². Write

    R=5/2,    k=n/R,    T=πR/2,    F=exp(−T/2),
    C=3π/80,    e*=F R² C.

Predict that **e\*** is the supremum of the error
coefficients allowing recovery of every sufficiently
large count. Treat e<e* and e>e* separately. We
make no prediction at equality.

The reason could be counts **two apart**. They
have the same marker phase modulo π. Their
frequencies differ by .8. The ripple can
subtract up to .5 from the difference. Each
estimated frequency may then need an error of
only .15 to hide which count was used.
Consecutive counts require a phase discrepancy
too. We predict the latter are easier to separate
near this error level.

## Positive side

Use the estimates through time four in [510's
extension](../510-quarter/README.md#a-smaller-error-through-time-four).
Keep its d, f, r, D and Δ(T). Predict that for
k≥4×10⁶ and

    e≤F R²(C−7700/k)

we have

    |r−k−D|<.15,
    π dist(f−n/2−Δ(T)/π, integers)<.000002.                  (1)

In converting each peak to v, retain the exact
sensor term e/(F R²) and charge O(1/k) for
variation of the damping if necessary. Use
k min(ρ,d)>π/2−1/k and keep π in the leading
term. Verify all finite estimates.

Use only candidates N above the given count
floor satisfying |r−N/R|<.4. This open interval
leaves at most two consecutive counts. For
each keep it only when

    π dist(f−N/2, integers)+λ|r−N/R| < π/4+.2λ              (2)

for some single λ≥0 fixed by the proof. The
two phase distances sum to π/2 at consecutive
candidates, while the two frequency distances
sum to at least .4. Thus at most one can pass.
To prove that the true count passes we seek

    |Δ(T)|+λ|D|+.000002 < π/4+.05λ.                         (3)

This treats both phase directions.

## Search before certification

As in [510](../510-quarter/PLAN.md#how-much-does-the-ripple-shift-a-return),
one can use the side y(s) of the ripple with
y(0)=.25+|D| and ∫₀ᵀ y=T/4−|Δ(T)|. It has
0≤y≤.5, |y′|≤.25, |y″|≤17/64, |y‴|≤.29 by
[511](../511-margin/). Search for a proof
that the integral exceeds

    π/16+λ(y(0)−.30)+.000002.

One approach is to integrate up to b≤T
and subtract λy(0) plus a combination of
values of y and y′ there or at other points.
Taylor's formula with integral remainder
leaves a piecewise cubic kernel against y‴.
Use nonnegativity for retained terms with
positive weight on y. Allow exploratory
choice of length, weights and knots. If needed
use the stronger correlated derivative bound
of 511 or the full interval method of 507.
Retain a rational certificate and check the
inequality two ways. A failed search will
leave the corresponding guarantee open.

## Negative side

Use every odd n≥10⁷ and n+2. At count n+2s,
s=0,1, take the phase ripple in angular
distance θ from the camera

    ψ(θ)=(2s−1)(5/16) sin(2θ).

Verify the four physical derivative bounds
on exp(iψ). At T we have Δ(T)=0 and
Dₛ=(1−2s)/4. Take the peak index
j=floor(n/2)+s and the next peak. Their
leading phase distances X are π/2 and −π/2.
On the common k=n/R scale expand each
predicted height divided by F as

    1+X/(2k)+[κ(T)+X²/8−X(2s/R+Dₛ)/2]/k².

Predict the mean of the two predictions for
each peak is a possible common report at

    e≥F R²(C+7700/k).

Check the error against each true height
including the different denominators n²
and (n+2)², gate order and continuity. The
construction may use a smaller budget than e
when e is larger.

## Checks before calculation

Use rational or integer enclosures in standard
Python. Keep all misses. For each count floor
m=10⁷,10⁹,10¹¹,10¹³ in order write one row
in tests.csv with columns

    floor,lower,limit_lo,limit_hi,upper,slack

Here lower and upper are the two sufficient
coefficients at k=m/R. Round lower down,
upper up and e* both ways in units of 10⁻¹².
Give the certified slack of (3), rounded down
in the same units. Predict each interval
straddles e* strictly and the last has width
below 10⁻⁸.

For each n=m+1 write a row in controls.csv
with columns

    n,h,l,cost0,cost2

Round the two common reports down in units
of 10⁻⁴⁰. Give explicit upper bounds on the
two costs (n+2s)² times absolute error,
rounded up in units of 10⁻¹². Predict both
costs below the corresponding upper coefficient
for the floor. Use unrounded reports for the
argument. Verify all constants and both tables
with a second calculation including direct
checks of the negative examples against
the peak bound. Check by default, with extra
reporting under `--details`.
