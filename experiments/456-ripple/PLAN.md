# 456 · Can a tiny ripple hide the Fibonacci flash?

[452](../452-native/) made Fibonacci counts bright in one
picture of the damped ring. The launch turned at exactly the
same rate everywhere. Here we keep every length, the same
push and the same total turns but shift the phase a little.

## Prediction

Keep R=5/2, α=(3−√5)/2, T=πRα and k=n/R as in 452. Let
0<δ≤1/4 in **radians** and choose a constant phase ψ. Use

    u_tt+u_t/2 = u_xx+(1−|u|²)u,       x modulo 2πR,
    u(0,x)=p(x)=exp(i kx+iδ sin(x/R+ψ)),      u_t(0,x)=−5p(x)/4.

At T call the count Fibonacci if the brightness exceeds
exp(−T/2). We predict two failures of this rule.

1. For n≥32,000/δ² the **mean brightness is below the
   threshold for every n** and every ψ. In particular it
   misses all sufficiently large Fibonacci counts.
2. Choose any fixed list of m≥1 camera positions. There is
   one ψ, independent of n, for which every camera is below
   threshold on every Fibonacci n≥32,000 m²/δ². A single
   camera at zero admits ψ=0.

The ripple adds zero net turns and the initial phase slope
stays positive. Its size and its slope error δ/R can be
arbitrarily small. This concerns the starting winding. The
field may pass through zero later. Neither the derivative of
the **complex field difference** nor its energy need stay
small uniformly in n. The test concerns this fixed brightness
cutoff, not arbitrary processing of a whole picture.

## The two returning waves

Remove the damping by y=exp(t/4)u. Then y_t(0)=−p and

    y_tt−y_xx=F(t,y),     F(t,z)=Cz−exp(−t/2)|z|²z,   C=17/16.

Compare y to z(t,x)=(p(x+t)+p(x−t))/2. At the two sampled
launch points, the ripple changes the relative angle. Thus

    |z(T,x)|²=cos²(π nα+a cos(x/R+ψ)),     a=δ sin(πα).           (1)

When n is Fibonacci the first angle is very near a multiple
of π. A fixed ripple can keep the cosine away from its peak.
We need to control the rest of the nonlinear wave as well.

### A bound uniform in position and phase

For n≥16,000 we claim

    |y(t,x)−z(t,x)|≤g=1400/n                 (0≤t≤3).            (2)

On the periodic extension of the ring integrate the forced
wave equation on the characteristic triangle. Equivalently,
differentiate the following integral twice and check the
initial values.

    y−z=−(1/2)∫_{x−t}^{x+t}p(r) dr
         +(1/2)∫₀ᵗ ∫_{x−t+s}^{x+t−s} F(s,y(s,r)) dr ds.

The integral gives local existence and uniqueness by contraction
on continuous functions near the initial waves, since F is
locally Lipschitz and the integration area tends to zero.
Bounded solutions continue on a finite interval by the same
argument on a short following strip, treating the earlier
part as known. Differentiation first gives continuous first
derivatives using the moving endpoints and then a classical
solution. All launch data are smooth.

In both p(r) and z(s,r), removing exp(i kr) leaves a complex
factor of length at most one, with derivative in r bounded by
δ/R. Removing that same carrier in F(s,z) leaves a factor
of length at most C with derivative at most 2δ/R. Indeed on
the unit disk the derivative of F has norm at most two. The
radial and tangential eigenvalues are C−3exp(−s/2)|z|² and
C−exp(−s/2)|z|². Integrating the carrier by parts bounds the
two integrals with z in place of y by a total of

    [1+tδ/R+Ct+t²δ/R]/k ≤ 5.5/k.

Until the first possible error of 1/8 we have |y|≤9/8,
so F is Lipschitz with constant 3 on the disk being used.
For E(t)=max_x |y−z| we get

    E(t) ≤ 5.5/k + 3∫₀ᵗ(t−s)E(s) ds ≤ (5.5/k) cosh(√3 t).

The last bound follows by iteration. The remaining term
is bounded by the largest E so far times 3ʲ t²ʲ/(2j)!,
which tends to zero. Since cosh(3√3)<100 the estimate is
below g<1/8. This precludes both a first exit and blowup
through time 3. This argument uses no smallness of kδ.

### Averaging and choosing the sites

Write q=2g+g². Then any point or mean of |y|² differs
from the corresponding |z|² by at most q. In these units
the brightness cutoff is one. At the observation time,
.9δ<a≤δ since sin(πα)>.9. For |w|≤1/3 we have
sin² w≥.95 w² by |sin w|≥|w|−|w|³/6.

Let B(a) be the mean of cos(2a cos χ) over a circle. It
is positive. The corresponding sine mean vanishes by
symmetry. Thus, for any n, the mean deficit in (1) is

    mean(1−|z|²)=[1−cos(2π nα)B(a)]/2
                 ≥ [1−B(a)]/2 ≥ .95 a²/2 > 3δ²/8.

At n≥32,000/δ² we have q<δ²/8. This leaves mean |y|²
below 1−δ²/4 uniformly.

For m fixed sites take the zeros of their individual cosines
as points on the ψ circle modulo π. A largest gap has length
at least π/m. Its midpoint stays at least π/(2m) from every
zero, giving |cos(x/R+ψ)|≥sin(π/(2m))≥1/m by concavity.
For Fibonacci n in range, the [452 estimate](../452-native/PLAN.md#why-fibonacci)
puts |π nα−πFⱼ₋₂|≤2/n for n=Fⱼ, F₁=F₂=1.
Thus after removing whole multiples of π the angle in (1)
has magnitude between .89δ/m and 1/3. Its squared sine
exceeds .75δ²/m². Since q<δ²/(8m²), all the observed
values of |y|² are below 1−δ²/(2m²).

## Finite certificates

Save lower bounds on the deficit **1−exp(T/2)|u|²**.
When a lower bound is negative, the estimate is inconclusive.
It does not establish a bright reading. The pure unperturbed
controls are known bright from 452. No trajectories or
inputs from earlier tables are needed.

Use δ=2⁻ᵇ in order b=3,6,10. For each use n=Fⱼ in order
j=22,…,50. Write r=π(nα−Fⱼ₋₂). Save 87 rows in `tests.csv`

    b,j,n,point,mean,node

with the following three signed bounds in order, rounded
down in units of 10⁻¹⁸.

    sin²(r+a)−q,       [1−cos(2r)B(a)]/2−q,       sin²(r)−q.

The point uses x=ψ=0, and the node uses x/R+ψ=π/2. The
last bound also describes what this coarser estimate gives
on the unrippled input. Predict each bound for the point
and mean turns positive at the indicated first j and stays
positive for all later tested j. Predict no positive node
bound. These are forecasts for the **certificate**, not
the first actual change of label.

| b | Point | Mean |
| ---: | ---: | ---: |
| 3 | 28 | 29 |
| 6 | 36 | 38 |
| 10 | 48 | 49 |

Then for each b use m=1,3,7,16 and the **first** Fibonacci
number n≥32,000 m²/δ². Save 12 rows of `controls.csv`

    b,m,j,n,sites,all_counts

in this order. With the same units and rounding, record

    sin²(a sin(π/(2m))−|r|)−q,        [1−B(a)]/2−q.

The second quantity lower bounds the mean deficit at this
and every larger count. Predict the first bound exceeds
.7δ²/m² and even 1.8δ²/m² for m≥7. Predict the second
exceeds .33δ². Check the analytic bounds including T<3,
sin(πα)>.9 and cosh(3√3)<100.

Use two standalone standard Python programs with integer
or rational outward bounds. In the driver compute π from
Machin's formula and roots by integer square root. Evaluate
r directly, and integrate the sine-square series at
r+a cos χ term by term with the moments of cos χ. Odd
moments vanish and the even moment of order 2l follows
from the previous one by multiplying by (2l−1)/(2l), by
parts. In the checker compute π from atan(1/2)+atan(1/3)
times four, roots by bisection, and use the alternating
error r=π(−1)ʲ((√5−1)/2)ʲ. Use the cosine formula above,
with B(a)=Σ_{l≥0}(−a²)ˡ/(l!)² by the same even moments
and the cosine series. Certify the series tails, floors,
signs and comparisons. Keep any missed predictions. Any
ambiguity or disagreement leaves that result open.
Check all rows by default and offer extra reporting under
`--details`. No pilot computations.
