# 514 · Two turns set the quarter-lap noise limit

**The limiting error coefficient is about
.10335367808.** Keep [510's single camera](../510-quarter/),
quarter-lap marker and two peak heights.
With continuous brightness errors at most
e/n², the exact limiting value is

    e* = (15π/64) exp(−5π/8).

For **every smaller e**, the reader below works
for all sufficiently large n. For **every larger
e**, arbitrarily large counts can give the same
two reports. Equality remains open.

The hardest comparison is between counts **two
apart**. Each extra turn shifts the predicted
phase by π/2 modulo π. Two extra turns leave
the same phase. The ripple can then spend its
full slope allowance on changing the apparent
spacing. Consecutive counts would also need to
overcome the phase difference.

## Finite guarantees

Use a known floor m≥10⁷. The [plan](PLAN.md)
gives R=5/2, k=n/R, T=πR/2, F=exp(−T/2)
and C=3π/80. Recovery holds up to and including
e=F R²(C−7700R/m). Ambiguity occurs at and
above e=F R²(C+7700R/m).

| Floor m | Recovery through | Ambiguity from |
| ---: | ---: | ---: |
| 10⁷ | .101664888541 | .105042467620 |
| 10⁹ | .103336790184 | .103370565976 |
| 10¹¹ | .103353509201 | .103353846960 |
| 10¹³ | .103353676391 | .103353679770 |

The bounds approach the same number as m
increases. They leave a gap at any fixed floor.

## Reader

Keep [510's gates and calculations](../510-quarter/PLAN.md#predictions-and-rule).
With h,l the last high and first low reports use

    w=b/F−1,    v(b)=w−w²/2,
    d=v(h)−v(l),    f=v(h)/d,    r=π/(2d).

List integers N≥m passing |r−N/R|<.4. Keep
the one passing

    π dist(f−N/2, integers)+1.18 |r−N/R| < π/4+.236.

Use the strict inequalities. No peak index or
time enters this rule. As in 510, observation
starts at launch and continues for about n/2
returns. The detector needs increasing precision
and an exact marker.

The first cut leaves at most two consecutive
integers. At consecutive integers the two angular
distances sum to π/2. The two spacing distances
sum to at least .4. The second cut therefore
keeps at most one. To show the true count passes,
we need both bounds (1) and the joint limit (3)
from [the plan](PLAN.md#positive-side).

## A short inequality for the ripple

Use [510's nonnegative function y](../510-quarter/PLAN.md#how-much-does-the-ripple-shift-a-return).
It has y(0)=.25+|D| and ∫₀ᵀ y=T/4−|Δ(T)|.
Here D is the mean of the two incoming phase
slopes at the marker and Δ(T) is the extra phase.
We have |y′|≤.25 and |y‴|≤.29 by the physical
derivative bounds in [511](../511-margin/PLAN.md#tighten-the-spatial-bound).
Consider

    L(y) = ∫₀^2.52 y − 1.18 y(0) − 1.34 y(1.96) − .5488 y′(.17).

L vanishes on every quadratic. Taylor's formula
therefore gives L(y)=∫₀^2.52 K(s)y‴(s) ds with

    K(s) = (2.52−s)³/6 − 1.34 (1.96−s)₊²/2 − .5488 (.17−s)₊.

A numerical search over the interval length
and the two sample positions suggested these
numbers. For each choice the three moment
identities fix the weights. Both exact checks
give ∫|K|<.069. Using nonnegativity up to T,

    ∫₀ᵀ y ≥ 1.18 y(0) − .5488/4 − .29·.069.

This proves (3) with λ=1.18 and slack over
.00043845915. In particular a ripple hiding
π/4 in phase cannot also hide .05 in slope.

## From raw errors to the two estimates

Follow [510's sharper derivation](../510-quarter/README.md#a-smaller-error-through-time-four)
for k≥4×10⁶. The scaled true peak costs
7486/k in (6) there. Through the needed
centers, tⱼ≤T+5.71/k, so F/Aⱼ≤exp(2.855/k)
is below 1+3/k. For e≤F R²(C−7700/k), the
measured peak therefore costs at most

    7486/k + (1+3/k)(C−7700/k) < C−213/k.

Adding the correction κ still costs less
than 1.875+.118<2. The gate and selection
arguments of 510 apply unchanged. Conversion
to v costs under 33/k more, giving the bound
E=C−180/k in (7) there.

Write ρ for half the true center spacing.
Then |d−ρ|≤2E/k² and

    k min(ρ,d) ≥ π/2−(π/8+2C)/k > π/2−1/k.

Thus the frequency error is below

    π E/(π/2−1/k)² + 5.71/(4k)
       ≤ (4/π)(C−180/k)(1+2/k) + 5.71/(4k) < .15.

Here 4C/π=.15 exactly. In 510's phase bound
replace .232 by .236 and 1.570795 by 1.57079.
The coefficient (3+1.83·.236)/1.57079 is
still below 2.2, giving an angular error
under 2.2π/k+20/k²<.000002. This proves (1).

## Two indistinguishable counts

Take any odd n≥10⁷. At n and n+2 use
[the opposite second harmonics](PLAN.md#negative-side)
with amplitude 5/16. They give zero phase
and slopes .25 and −.25 respectively.

To check admissibility write p=ψ′. Bounds
on |p|, |p′|, |p″| and |p‴| are .25, .2,
.16 and .128 in physical units. After dividing
the derivatives of exp(iψ) by the unit phase,
use the following absolute bounds on the
two components.

| Order | Real | Imaginary |
| ---: | ---: | ---: |
| 1 | 0 | .25 |
| 2 | .25² | .2 |
| 3 | 3·.25·.2 | .16+.25³ |
| 4 | max(.25⁴+4·.25·.16, 3·.2²) | .128+6·.25²·.2·.4 |

The fourth real part is p⁴−4p p″−3(p′)²
with p″=−.64p. Its imaginary part is
p‴−6p²p′. The product of a squared cosine
and a sine has magnitude ≤√(4/27)<.4.
Every row has length at most .25.

### Accuracy of the common pair

At count n+2s write K=k+2s/R, Dₛ=(1−2s)/4
and a=2s/R+Dₛ, either .25 or .55. For
X=π/2,−π/2 the center has y=T−tⱼ with
|y|≤|X|/(K−.25)<1.58/k. Thus

    |(k+a)y−X| ≤ y²/8,
    |y−X/k+aX/k²| < 1/k³.

The latter bound follows by replacing 1/(k+a)
by 1/k−a/k² with error ≤a²/k³.
The true height divided by F is within
7600/k³ of

    Pₛ = 1+X/(2k)+[κ(T)+X²/8−aX/2]/k².

Indeed 510's peak error costs ≤1.001·7486/k³.
On the k³ scale the exponential exp(y/2) costs
under 2 more, using |y−X/k|<1/k² for the
square and a cubic tail ≤1.001·.79³/6.
Replacing exp(y/2)κ(T−y)/K² by κ(T)/k² costs
under 7, using |κ|≤1.875, |κ′|≤.43,
|exp(y/2)−1|<1/k and |1/K²−1/k²|≤1.6/k³.
Together these fit inside 7600.

Report F(P₀+P₁)/2 at each peak. Since
|P₀−P₁|/2=C/k², the largest raw error times
the appropriate squared count is bounded by

    F(R+2s/k)²(C+7600/k) < F R²(C+7700/k).

For the last step use
(1.6+.64/k)(C+7600/k)<100.
This bound on the coefficient stays below
.106. The gate argument for these examples
uses the same estimates as above, since
7486/k+(1+3/k)(C+7700/k)<.125.
The two peaks at j=floor(n/2)+s and j+1
straddle F, as do the reports. All earlier
peaks exceed F. Realize each report by a
constant offset during its peak and connect
offsets continuously at low brightness as
in [510](../510-quarter/PLAN.md#construct-possible-reports).
Taking any odd n≥m gives the stated ambiguity.

## Verification

Both predictions and all eight table rows
passed. The last interval has width below
4×10⁻⁹. The estimates of 510 are analytic
inputs. The programs check the new constants
and construct possible reports directly.

[The driver](tolerance.py) bounds ∫|K| by
the absolute Bernstein coefficients times
the piece length divided by four, splitting
near each sign change. [The checker](check.py)
uses chords at spacing .01 and |K″|≤2.52
inside each cell. It also brackets each
phase center in the two examples per row
and applies the true peak bound directly.

Both use rational arithmetic. The two
independent π and exponential evaluations
have errors below 10⁻¹¹⁵. In the tables the
largest count is below 2×10¹³. Even after
scaling heights by squared counts, errors
are below the 10⁻⁶⁰ guard used before
rounding and comparing. The height formulas
involve only bounded multipliers and division
by frequencies or factors above .99.

[Tests](tests.csv) gives the two bounds,
the limit rounded both ways and the slack
of (3), in units of 10⁻¹².
[Controls](controls.csv) gives common reports
rounded down in 10⁻⁴⁰ and cost bounds rounded
up in 10⁻¹². All decisions use the unrounded
reports. To regenerate and verify in this folder,

    python3 -B tolerance.py
    python3 -B check.py --details
