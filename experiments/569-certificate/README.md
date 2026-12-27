# 569 · A certificate for a collision between release times

**Two different releases can give exactly
the same energy and momentum for opposite
inputs.** This is a computer-assisted
conclusion for one launch family under
the arithmetic assumptions below. The
missing datum in
[566](../566-invariants/README.md#could-even-a-nonlinear-reader-fail)
was the release time. That study found a
loop around zero and bounded how much it
could bend between samples. It needed the
computed vectors at the sample times to
be within .002 of the continuum answers.

Here we construct explicit approximate
waves. We bound how much they miss the
field equations **including between grid
points**. An energy inequality then bounds
how far the true waves can be from them.
This is an a posteriori error estimate.
The certificate uses the [plan's](PLAN.md)
fixed inputs and error thresholds.

## The continuous model

Use [the launch of 565](../565-release/)
with denominator 30, shift −5/8, pulse
amplitudes .68,.71 and signs 1,ρ. Write
Y=(u−1,v) as four real fields. On the
periodic line of length 96 the coupled
equation is

    Y_tt − Y_xx = f(Y),
    f₁ = (1−|u|²−2|v|²)u,
    f₂ = (1−2|u|²−16|v|²)v.

We work with the classical solution up
to release. The compact bumps have 15
continuous derivatives. Local existence
and uniqueness follow by iteration of
the one-dimensional wave integral on a
short time interval. On bounded fields
the cubic is Lipschitz and the integral
of a bounded source costs at most half
the squared interval length times its
bound. The conserved energy bound in
[566](../566-invariants/README.md#how-much-can-the-curves-bend)
keeps the fields bounded. On any finite
time interval the first derivatives stay
bounded too by differentiating the cone
integral at its edges. This permits
continuation. Further derivatives needed
here follow by differentiating the source.
The released detector has its own positive
conserved energy and the same argument.

At time 16 observe the detector's

    R=(E,P)/|Q|,    |Q|=√5 J₁₆/900 > .0055,

with the integrals and cosine moments
of 566. The charge Q stays fixed. Since
E,P stay fixed after release, use each
coupled trajectory only up to its latest
possible release time.

## A candidate on continuous space and time

Use N=3073 equally spaced points starting
at x=−2 modulo the period. Put d=96/N.
Every real nodal array denotes the unique
trigonometric interpolant with frequencies
−1536 through 1536 in turns per period.
By orthogonality its L² norm equals the
square root of d times the sum of squared
samples. Its supremum is at most √(N/96)
times that norm, by Cauchy–Schwarz. The
frequency bound for derivatives is
Ω=π/d<101 radians per unit length.

For each step of duration h=1/64 define

    θ=(t−t_start)/h,    y(x,t)=Σⱼ aⱼ(x) θʲ,    j=0,…,12.

The arrays produced by the [driver](certificate.py)
define these coefficients. They need not
be exact Taylor coefficients. For the
constant term the driver takes the exact
sum of a high and a small low array. The
first coefficient is the current velocity
times h. Higher coefficients approximate
the recurrence

    64²(j+2)(j+1)aⱼ₊₂ = ∂ₓₓaⱼ + [θʲ] f(y).

The [checker](check.py) also evaluates
a second candidate using only the high
array at each start. It tests the full
polynomial defect directly. Both use
the same generated coefficients and
the same readout function.

## How the residual bounds the true wave

Put e=Y−y and let λ≥1 be a mass used
in the norm, fixed within each step.
Use ordinary spatial L² norms and set

    r²=‖e_t‖²+‖e_x‖²+λ²‖e‖²,
    b ≥ sup_t ‖y_tt−y_xx−f(y)‖.

If the eigenvalues of −Df lie in [l,H]
on the line between the two fields, set

    g=max(H−λ²,λ²−l)/(2λ).

Differentiate r²/2 and integrate the
gradient term by parts. This pairs e_t
with f(Y)−f(y)+λ²e minus the defect.
The Jacobian is symmetric. Use the mean
of that matrix along the line and
2λ‖e_t‖ ‖e‖≤r². Hence r′≤g r+b,
also as an upper right derivative at
zero. At **every** time in the step

    r ≤ exp(gh)(r_start+h b).

At a step boundary add the norm of the
jump in the approximate wave and velocity.
Changing λ costs at most a multiplier
max(1,λ_new/λ_old). The driver carries
the contributions from launch, jumps and
forcing separately. For 0≤x=gh<3 use
exp x≤1+x+x²/[2(1−x/3)] by summing a
geometric majorant for the series tail.

### Enclosing the Jacobian

Use a tube r≤.00005. By the periodic
variation inequality of 566,

    sup |e|² ≤ ‖e‖²/96 + ‖e‖ ‖e_x‖ ≤ r².

Bound the candidate at grid sites by
the extrema at θ=0 plus or minus the
sum of the coefficient maxima at j≥1.
For the minimum of |u| allow half the
largest adjacent difference of initial
values, since interpolation of two
complex values can reduce the modulus.
Equivalently interpolate the initial
values first, then add the time terms
by convexity of each chord bound.
Spatial interpolation between sites
costs at most

    (d²/8) √(N/96) Σⱼ ‖∂ₓₓaⱼ‖.

This follows by projecting the vector
error onto its own direction and using
the scalar linear interpolation bound.
Include the tube, giving m≤|u|≤U and
|v|≤V. We check U<1.75 and V<.15.

In directions perpendicular to u and v
the eigenvalues of −Df are
|u|²+2|v|²−1 and 2|u|²+16|v|²−1.
The radial block adds a positive
semidefinite matrix to that diagonal,
namely twice the matrix with entries
1,2,2,16 scaled on both sides by
diag(|u|,|v|). Thus l=m²−1 works.
Use the larger eigenvalue of

    [ 3U²+2V²−1     4UV        ]
    [ 4UV           2U²+48V²−1 ]

for H, by taking absolute components in
the quadratic form. Zero radii follow
by continuity. The driver uses λ near
√max(1,(l+H)/2). The bound uses the
actual stored λ. If the propagated
radius stays strictly inside the tube,
a first exit is impossible. This closes
the estimate without assuming that the
two trajectories remain close.

## Launch and spatial errors

### Interpolating the launch

On each pulse interior continue the
analytic formula onto disks of radius
two. This continuation is only for
bounding derivatives on that piece.
The bump has modulus at most
cosh(π/8)¹⁶<3.5. The displacement u−1
has modulus below 14 there, and v below
3.5 exp(4)/30<7. Each pulse occupies
length 16. Cauchy's derivative estimate
therefore gives, with D=200·15!/2¹⁵,

    ‖Y⁽¹⁵⁾‖ ≤ D,    ‖(Y_t)⁽¹⁴⁾‖ ≤ D

for spatial derivatives at launch.
Indeed u_t is ±u_x on each separate
pulse and v_t=(2v_x−iv)/√5. For
displacement even √(32·14²+16·7²)<85
in place of 200 suffices. The vanishing
of the bump to order 16 at each edge
permits these weak derivatives after
joining to zero.

For any array sampled from a function
with pth derivative norm ≤D, the modes
above the grid band have norm ≤D/Ωᵖ.
They also add into the retained modes
upon sampling. In each retained bin
the added frequencies have magnitudes at
least (2j−1)Ω for the jth one on each
side. Cauchy–Schwarz and Parseval give an
alias norm ≤2D/Ωᵖ because
2Σⱼ≥₁(2j−1)^(−2p)<4 for p≥2.
One derivative costs a factor Ω in
these bounds. Thus with Ω>100, λ≤3
the total launch interpolation error
is below 20D/100¹⁴<10⁻¹⁶.

The [launch routine](certificate.py)
uses 85-digit decimal arithmetic, π to
over 70 places and Taylor series for
sine and cosine through degrees 181
and 180. For |x|≤16 the first omitted
term is below 16¹⁸¹/181!<10⁻⁹⁰.
The absolute Taylor terms sum to at
most exp(16)<10⁷, with fewer than
1,000 elementary roundings along any
term and sum. The input coordinates
use exact integer numerators. The
angle errors including the π truncation
are below 10⁻⁶⁸ before the bump powers.
Powers through 16 on arguments of
modulus ≤1, the next sine and cosine,
and the final products leave error
below 10⁻⁵⁸ per entry.

The initial velocity has sampled norm
below two by the launch energy and the
tail estimate. Rounding it once to
binary64 costs less than 3·10⁻¹⁶.
For displacement the driver records the
small remainder after rounding as a
second binary64 number. Even after
multiplying by 102 for the energy norm,
that double rounding costs below 10⁻²⁶.
Start the driver with 10⁻¹⁵. The checker
drops the low part. The displacement
has norm below two since |exp(iφ)−1|≤|φ|
and the bumps are disjoint. The checker
therefore starts with 10⁻¹³.

### The Laplacian

Write D now for the positive centered
difference (2I−S−S⁻¹)/4 with S one
grid shift. On a Fourier component of
phase increment ξ, |ξ|<π, its symbol is
z=sin²(ξ/2). Use

    ξ² = 4 asin²√z = Σⱼ≥₁ cⱼ zʲ,
    cⱼ = 2·4ʲ/[j² (2j choose j)].

For example, the function w(z)=4 asin²√z
satisfies z(1−z)w″+(.5−z)w′=2 with
w(0)=0. Matching coefficients gives
c₁=4 and cⱼ₊₁/cⱼ=2j²/[(j+1)(2j+1)].
The positive coefficients sum to π² by
letting z increase to one. Thus on any
coefficient a the approximation

    ∂ₓₓa ≈ −Σⱼ₌₁¹¹ cⱼ Dʲa / d²

has L² error at most 10‖D¹²a‖/d².
This includes modes right up to the
edge of the band.

### Cubic aliasing

Each Dʲ gives two useful bounds on a
coefficient. Its modes above N/4 in
absolute turn count have L² norm at most
2ʲ‖Dʲa‖. Above N/8 the bound is
7ʲ‖Dʲa‖. These follow from the symbol
since sin²(π/8)>1/7. Take the tightest
available j at each cutoff. Use sums
over the time coefficients, or apply
the same j throughout. Call the two
bounds H₄ and H₈.

Remove the modes above N/4 from y,
then split what remains into low modes
through N/8 and the middle band. The
first removal changes f by at most
12H₄ in L². Indeed √(N/96) H₈<.0001,
so the Jacobian estimate above applies
along the segment using U=1.8 and V=.2
and gives norm below 12.

For the rest, expand f at the low part.
The low term and the term linear in the
middle band fit the grid, since
N/4+2(N/8)=N/2 and N is odd. The rest
costs at most 128√(N/96) H₈². To see
this, the cubic is a trilinear expression
on the physical fields, with one inner
product and one vector per term. Its
operator norm is at most 16 by applying
Cauchy–Schwarz to the two input field
norms in the inner products, since all
couplings are ≤16. The low part has
supremum below 2. The three terms with
two middle factors plus the pure middle
term fit the stated bound.

Finally, at most two discarded cubic
modes fold into any grid frequency.
Their folded sum has norm at most √2
times the discarded norm. The discarded
and folded spectra are disjoint. Hence

    ‖f(y)−interpolant of its samples‖
        ≤ √3 (12H₄ + 128√(N/96) H₈²).

## What the computation assumes

The error estimates are computer assisted.
They assume ordinary nearest binary64
arithmetic for real arrays and scalars
with unit roundoff 2⁻⁵³, correct binary
scaling, no overflow and ordinary sums
of products. We allow subnormal rounding
and use the specified decimal arithmetic
at launch. The certificate uses no FFT
library accuracy assumption. The extra
finite difference comparison is purely
numerical. Neither program verifies the
Python runtime or processor.

Here are the arithmetic details. Write
ε=1.12·10⁻¹⁶. A path through k elementary
roundings of a sum of products can be
charged kε times the sum of the absolute
terms, by expanding the factors 1+δ and
using (1+2⁻⁵³)ᵏ−1≤kε for k≤10⁶.
This allows cancellation. Positive sums
of squares and scalar bound calculations
have additional relative guards of 10⁻⁷
in the driver or 10⁻⁶ in the checker.
The longest single norm sums 4N squares.
Even 10⁶ roundings cost below 10⁻⁹
relatively for positive terms. Norms add
10⁻¹⁵⁰ or 10⁻¹⁰⁰, covering underflow in
the sums of squares. Individual absolute
underflow errors below 10⁻³⁰⁷ are also
negligible within those guards. Bounds
involving subtraction use separate
absolute slack, including 10⁻⁹ in field
extrema and 10⁻¹¹ in the extremal
eigenvalues. The latter calculation uses
the larger root with a sum of squares
under the radical. All input magnitudes
there are below 20, and the Euclidean
norm is Lipschitz even near a repeated
eigenvalue. The checker increases the
slacks to 10⁻⁶ and 10⁻⁸ respectively.

### Driver defect

The [driver](certificate.py) evaluates
D by two first differences divided by
two. Both contract the L² norm. With a
split first input, form the first
differences separately and add. If b
is the norm of the computed first
difference of the high part plus the
norm of the low part, charge 4εb for
the first D. This covers each difference
rounding, their sum and the final
difference. At each subsequent D add
3ε times the norm of the current array.
Errors already present do not amplify.

For zⱼ the computed Dʲa and bⱼ this
accumulated error, the Laplacian error
used for each coefficient is

    [Σⱼ₌₁¹¹ cⱼ(bⱼ+16ε‖zⱼ‖)
       + 10(‖z₁₂‖+b₁₂)] / d².

The 16 covers rounding the weight and
product, ten additions and four for
d² and division, including computing d.
Use ‖zⱼ‖+bⱼ also for the alias test.
The bound on ‖∂ₓₓa‖ adds this error
to the computed Laplacian norm.

For force arithmetic only, omit the low
part of a₀ and pay 12 times its norm.
Put X=u−1. The radial factors are

    −2 Re X − |X|² − 2|v|²,
    −1 − 4 Re X − 2|X|² − 16|v|².

They multiply 1+X and v. Take R,S as
the sums over time coefficients of the
nodal maxima of |X|, |v| respectively.
Let r₀,s₀ be corresponding sums of
L² norms. A bound on the sum of the
absolute term norms is

    (1+R)[(2+R)r₀+2Ss₀] + (1+4R+2R²+16S²)s₀.

Here absolute products can first be
grouped within each real-vector inner
product using Cauchy–Schwarz. Charge
56ε times this bound. The two time
convolutions use at most 13 products
each per component with fewer than 56
successive roundings on any term.

Forming aⱼ₊₂ for j through 10 costs
another 4ε times the sum of computed
force and Laplacian coefficient norms
in the defect, by the rounded addition
and division. At degrees 11 and 12
charge the entire computed Laplacian.
For force degrees 11 through 36 use the
positive polynomial majorant obtained
by replacing X,v by their nodal maximum
series and taking all signs positive.
Multiply the tail sum by √96. No time
integration truncation beyond this is
needed because the candidate and cubic
are polynomials.

### Jumps

The driver sums the displacement
increment from the top degree down
and adds the old low array. It uses
[the error-free TwoSum transform](https://www.tuhh.de/ti3/paper/rump/OgRuOi05.pdf#page=7) on the
high array and this final increment.
For s=round(a+b), z=round(s−a) the
stored remainder is (a−(s−z))+(b−z)
with each operation rounded. Together
they represent a+b exactly under the
stated binary arithmetic.

Writing mⱼ=‖aⱼ‖ for j≥1, charge for
the remaining rounding

    displacement  ε [2‖low‖ + Σ (j+2)mⱼ],
    velocity      ε Σ 64j(j+2)mⱼ.

Each term sees at most j+2 roundings
in the reverse sums, including the
coefficient multiplication. Multiply
the displacement bound by 101+3 for
gradient and mass, then add the velocity
bound. The code uses π rounded up to
3.142 in Ω for this purpose.

### A second, coarser budget

The checker takes the stored coefficients
as its input. It does not assume they
satisfy any time recurrence. Its function
direct forms the complete polynomial of
degree 36 for the nodal defect, using
the physical u instead of expanding
around one. Sum the norms of all its
coefficients. Apply separate Laplacian
and alias bounds as follows.

* For S=Σ‖aⱼ‖<20, compute D by first
  differences in the opposite order.
  At power k add (2k+1)·1.13·10⁻¹⁶ S
  to the sum of computed norms to obtain
  Bₖ. Use these in both alias bounds.
  For the Laplacian use
  10300(B₁₂+70·1.13·10⁻¹⁶ S).
  Here π²/d²<10300. The 70 covers
  22 differences, 20 rounded operations
  in the weight recurrence, 11 terms
  with a product and sum on any path
  through accumulation, and the final
  scale. These errors use Σ cⱼ<10
  and contraction of every D.
* Reserve 10⁻¹¹ for forming the remaining
  defect. The sums of coefficient
  maxima are below 2.5,.2 for u,v.
  Absolute force terms therefore cost
  below √96 times
  (1+2.5²+2·.2²)2.5+(1+2·2.5²+16·.2²).2,
  below 220 in summed norms. There are
  under 100 roundings per term including
  forming u, the two products of series,
  and adding the Laplacian and acceleration.
  The computed Laplacian sum is below
  50. The acceleration terms themselves
  cost under 280 by the triangle inequality
  with the computed defect below 10⁻⁸,
  even allowing 100ε times the total
  size back on the right. Thus 10⁻¹¹
  covers these operations.
* Compute the jumps by direct endpoint
  subtraction. Allow 2·10⁻¹⁵ times
  the norm sums of the displacement
  and velocity series respectively
  for up to 15 roundings, including
  subtraction. Here subtraction rounding
  can also be charged using the computed
  jump norm's relative guard. Allow 102
  for the displacement-to-energy factor
  since √(Ω²+λ²)<102. Propagate with
  the same λ values, separately bounded
  growth and exp(gh) rounded up by a
  factor of 1.000001.

This second budget does not use TwoSum
or rely on exact reversal of a step.
It still assumes the specified launch,
arithmetic and energy argument. In its
scalar bounds we assume exp and hypot
accurate to 10⁻¹² relatively on the
small arguments used.

## From the tube to energy and momentum

Evaluate v and w=v_t by Horner's rule
at the release nodes. The velocity
polynomial coefficients are 64j aⱼ.
The summed coefficient norm of y is
below 30. Even allowing 30 roundings
on each term gives absolute errors
below 2·10⁻¹³ for v and 10⁻¹⁰ for w
in L² before dropping the low array.
The latter array costs below 10⁻¹²
in v, or 101 times that after a spatial
derivative.

Use the centered first difference for
v_x with the weights obtained by
differentiating the squared arcsine series,

    ξ = sin ξ Σⱼ≥₀ (j+1)cⱼ₊₁ zʲ/4.

The weights decrease from one. The tail
from j=11 costs at most π z¹¹ by shifting
the same positive series down 11 places.
The code checks ‖D¹¹v‖<10⁻¹² before
allowing rounding. The norm of v is
below .18, so 10⁻¹⁴ covers its difference
power errors. Charge another
60ε·11·.18/d for forming the derivative.
Together the numerical errors in the
triple (v,v_x,w) cost less than 10⁻⁹.

Quadratic integrals are exact on the
grid before rounding. To bound quadrature
for 4|v|⁴, discard the modes above N/4.
The code checks their norm below 10⁻⁹,
including the difference-power guard.
The retained quartic integrates exactly
because N is odd. In both the sample
and continuous norms the supremum stays
below .16 during this removal, by the
field bounds and √(N/96) times the
discarded norm. The quadrature cost is
at most 2·16·.16³√96·10⁻⁹. Arithmetic
in the integrals costs less than 10⁻¹⁰
before division, since all sums are
bounded by the sum of absolute terms,
below one, with fewer than 20,000
roundings per term.

The measured triple has norm below .169.
With the tube and numerical errors it
stays below .17. Thus the energy has
Lipschitz constant .17(1+16·.16²) on
the relevant segment and the momentum
has constant .17, by differentiating the
integrals. The Euclidean combination
divided by |Q| is below 60. Including
rounding of Q and of the table entries,
the total vector error is bounded by

    60r + 10⁻⁶.

At time 12 the extra sample lies on a
grid node. The pointwise tube and V<.15
give intensity error ≤.31r+10⁻¹⁰,
including the low array and rounding.

## What passed

Both trajectories stayed inside their
tubes. The [driver diagnostics](controls.csv)
give the following bounds, rounded up.
The exponent column integrates g.
The remaining columns are propagated
contributions to r at the final release.

| ρ | Exponent | Initial data | Jumps | PDE defect |
| ---: | ---: | ---: | ---: | ---: |
| +1 | 9.149 | 1.57·10⁻¹¹ | 1.43·10⁻⁹ | 9.31·10⁻⁹ |
| −1 | 8.087 | 4.44·10⁻¹² | 4.04·10⁻¹⁰ | 2.64·10⁻⁹ |

The largest of the [962 vector error
bounds](tests.csv) was .000001645007.
Even the checker with its coarser
estimates bounded the errors by .000355
and .000101 respectively. The independent
finite difference calculation from 566
agreed with every saved vector to within
9·10⁻¹¹. This last comparison checks
the model and implementation. It does
not enter the error proof.

Use the difference of the two rounded
vectors at each boundary node of the
rectangle. Both winding calculations
gave **−1**. One counted crossings of
the positive horizontal ray, the other
used the positive vertical ray. Both
used integer geometry and checked the
closest points on the segments, obtaining
clearance above .00446. Every computed
A was below 2.38. Thus the true nodal
A stays below 2.5. The same deformation
argument as in [566](../566-invariants/README.md#why-a-turn-around-zero-implies-a-collision)
now applies. Two errors of .002 and the
.000121 interpolation allowance together
are smaller than the clearance. The true
boundary winds around zero and some
interior pair of times has equal R.

The proof gives existence. It neither
locates a unique pair nor proves that
the two signs can coincide at a common
release time. Even an exact nonlinear
reader of E,P,Q alone cannot always
recover the product on this family.
Q is identical by construction.

**A saved earlier reading distinguishes
these two inputs.** The intensities at
x=−2 and time 12 were .000875204147
and .000781344193. Their gap exceeds
.0000938. Even the two coarser intensity
error bounds together were below .00000031.
This sample requires timing and memory
before either possible release. It does
not distinguish the individual signs
within a conjugate pair.

    python run.py 569
    python -B experiments/569-certificate/check.py --details
