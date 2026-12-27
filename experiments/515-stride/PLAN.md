# 515 · Two heights farther apart

Can one camera save two heights and tolerate
more error by waiting longer between them?
Use [510's smooth ring, gate rule and quarter
lap](../510-quarter/PLAN.md), R=5/2, n≥10⁷
with no ceiling, k=n/R, T=πR/2 and F=exp(−T/2).

## Prediction

Choose γ in [0,1] before starting. Allow
continuous additive error in raw brightness
up to

    ε=n^(−3/2) (n/10⁷)^(γ−1/2).

Predict recovery for every allowed launch.
In particular γ=1/2 gives error n^(−3/2)
with a local counter ranging over O(√n)
values. The camera observes continuously,
with no tally of the returns before the
marker. The clock can change speed as in 510.

Wait for .04, then .10, then .04. Keep the
maximum between the last two crossings and
repeat from waiting for .10. Find the first
such maximum strictly below F. Save **the
next maximum b**. Define

    m = floor(40000 [π/(4·10⁶ (1−b/F))]^γ).                  (1)

Count m more returns and save the maximum
b′ on the last one. The reader receives
only b,b′ and knows the fixed settings.
Recompute m from the identical b and put

    x=−2 log(b/F),    x′=−2 log(b′/F),    r=mπ/(x′−x).

List counts N≥10⁷ with |r−N/R|≤.382. For
each put u=max(0,|r−N/R|−.132). Keep N if

    π dist(rx/π+N/2, integers) < T/4−2(.25+u)²+.002.         (2)

The use of identical data in (1) matters.
The floor can change at arbitrarily close
heights. This model includes any error
before storing b. Further corruption of b
between counting and reading is outside it.

## Bounds to check

Write K=4·10⁶, δ=(k/K)^(γ−1)/2000.
Then δ≤1/2000, kδ≥2000 and ε=δ/(R^(3/2)k).
For a peak with phase center tᵢ through time
four, use the [refined 510 bound](../510-quarter/README.md#a-smaller-error-through-time-four)
and the same gates. For measured maximum bᵢ
predict

    |−2 log(bᵢ/F)−(tᵢ−T)| < 3.78δ/k.                         (3)

If b corresponds to center j, j−1 is low
and j−2 is at or above the marker. The
successive center gaps lie between π/(k+.25)
and π/(k−.25). Check

    3.139 < k(tⱼ−T) < 6.286,
    1.568 < k(1−b/F) < 3.145,
    19.8 kδ < m < 40.5 kδ.                                   (4)

In particular, all required swings end
before time four, and the extra count is
of order n^γ. First justify reaching b by
the gates without assuming (4). Then apply
(3) to the later return.

Let Δ(t) be the camera phase perturbation of
510 and D=Δ′(T). The true center spacing
over m returns estimates k plus the average
of Δ′. Use |Δ″|≤.25 and (3) to show

    |r−k−D| < .132,
    |rx+π(n/2−j)+Δ(T)| < .002.                               (5)

Since |D|≤.25 the true count is listed, and
the list has at most two consecutive counts.
One side of the ripple must undo its phase
change. The simple bound |Δ″|≤.25 in 510
gives |Δ(T)|≤T/4−2(.25+|D|)². This should
suffice for the true count to pass (2).
For adjacent counts u₀+u₁≥.4−2·.132.
Their predicted phases are π/2 apart, so
concavity should exclude the second count.

## Test reports

For n=10⁷,10⁷+1,10¹⁰,10¹⁰+1 take γ=0,1/2,1.
Use a camera at angular zero. Use the five
[profiles of 510](../510-quarter/PLAN.md#construct-possible-reports)
in the same order. They give Δ(T+y) as

    0,     ∓.26 sin(2y/R),
    ±(R/4) Σⱼ (−1)ʲ aⱼ cos((2j+1)y/R)/(2j+1),

where aⱼ are 510's listed coefficients
starting with j=0. Use exact peaks up to
j−1 where j=floor(n/2)+2, except take one
earlier for even n in case 4. Verify the
first strict low is j−1.

For σ=−1,1 set the reports b,b′ at i=j,j+m
respectively by

    z=π(i−n/2)/k,      y=z−Δ(T+z)/k,
    bᵢ=F exp(−y/2) ± .9σε,

using plus at j and minus at j+m. Use (1)
on the first report before constructing
the second. The center error in y should
be bounded by .25/k² using |Δ′|≤.25 and
|Δ|<1. Verify that each report is possible
by the actual peak bounds. A constant
offset on each measurement, with continuous
changes at low brightness, realizes such
individual shifts. Apply (2) to the exact
reports. Also try rounding Rr alone and
picking the listed candidate with the
smaller left side of (2) alone. Break a
rounding tie upward and a phase tie toward
the smaller candidate.

Use tests.csv in nested order n,γ,case,σ,
120 rows with columns

    n,g4,case,sign,j,m,b,bprime,first,last,answer,rounded,phase

Here g4=4γ. Give heights rounded down in
units of 10⁻³⁰ for display. Predict all
full answers correct, with at least one
failure each for rounding and phase alone.

## Floor boundary controls

For p=1,2,10 take n=10⁷p⁴, γ=1/2,3/4,1
and ξ=−1,0,1. Use profile 0 as above, with

    b  = F(1−π/k+ξ/k²),
    b′ = F exp(−π(m+2)/(2k)).

Predict m=40000p^(4γ) except one less at
ξ=−1. Treat ξ=0 by identity to avoid assuming
a side at equality. Check feasibility as
above. Predict every recovery succeeds but
if the reader uses m+1 on this same pair,
the resulting list misses the true count.

Write controls.csv in nested order p,γ,ξ,
27 rows with columns

    n,g4,xi,m,b,bprime,answer,wrong_gap

Use the same height units and give the
absolute difference between the true count
and Rr with the incorrect stride, rounded
down to an integer. Keep missed forecasts.
Use standard Python and guarded comparisons,
with independent replay by check.py checking
all rows by default and extra reporting
under --details. Document the numerical
bounds, including any unresolved rounding
or comparison.
