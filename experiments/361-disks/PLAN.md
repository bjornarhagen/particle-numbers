# 361 · Count turns in two disks of one photograph

[357](../357-bright/) takes a square root before
averaging in height. A camera looking down the
axis may see only the total brightness along each
line. Can it still count the turns? We predict
**yes, with two disk totals**. We will also test
how few photons may reach these disks.

## Prediction and assumptions

Use the assumptions of 357 with smooth V. Take
the undamped equation of [04](../04-core/),

    v_tt = Δv + [g(1−|u|²)−1−16|v|²]v,     g>0,
    v = exp(iωt)V,     ΔV + F V=0,
    F = ω²+g(1−|u|²)−1−16|V|².

The bounded field V on three-dimensional space
has finite integral of |V|²+|∇V|². Its amplitude
A=|V| depends only on radius ρ from the known axis
and height z, and is positive off the axis. Take
|u|² bounded and continuous. Use a known **global**
bound K>0 on |F|. The other field need not appear
in the image.

Write m for the signed turns around a horizontal
circle and l=|m|. Consider a parallel view down
the axis. At image position x integrate |v|²
through all heights. Let S(r) be the total
intensity in the centered disk of radius r,

    S(r)=∫_{|x|≤r} ∫ A(|x|,z)² dz d²x.

Use the following rule.

1. Take R with K R²≤1/4.
2. Read S(R/2) and S(R), allowing up to 10%
   relative error independently on each. Use
   the same unknown positive gain on both.
3. Divide the larger disk's reading by the
   smaller disk's reading. Round the base-four
   logarithm of this ratio to the nearest whole
   number and subtract one.

Predict the answer is **always l**. The extra
one accounts for area. Both signs give exactly
the same picture. More precisely put n=2l+2.
We predict for K R²≤n/8 that

    |log(S(R)/S(R/2))−n log 2| ≤ 21/64.                   (1)

Thus a known lower bound on l can allow larger
disks. All unmarked logarithms are natural.
The conclusions concern the stated steady family.
They do not apply to general launches such as
[298](../298-carrier/).

## Move the radius power into the dimension

The [current argument in 357](../357-bright/PLAN.md#why-the-extra-phase-must-vanish)
gives V=A exp(i mφ+iα) with constant α and azimuth
φ. In particular F is axisymmetric. Write

    D(ρ,z)=A(ρ,z)/ρ^l.

As [at a single height in 357](../357-bright/PLAN.md#at-a-single-height-for-smooth-fields),
regard ρ as the length of a vector in n=2l+2
dimensions. D extends to a positive twice
continuously differentiable function of that
vector and z. Indeed smooth rotation symmetry
leaves only radial powers l,l+2,… in A's Taylor
expansion on horizontal rays. Direct substitution
in the real equation gives

    ΔD = D_ρρ + (n−1)D_ρ/ρ + D_zz = −F D.

The mass assumption gives D in L² of the new
space, since ρ^(n−1) D²=ρ A². Put

    J(ρ)=∫ D(ρ,z)² dz,      S(r)=2π ∫₀ʳ ρ^(n−1) J(ρ) dρ.

We need quantitative control of J. The equation
for D bounds its Laplacian. Squaring D also
introduces its **gradient** into the Laplacian.
We first bound the vertical part at each radius.

## A height estimate from positive Gaussian averages

In this section and the next we may replace D by
a smooth positive Gaussian average of D. For clarity,
let H_t be convolution in n+1 variables with the
kernel

    (4πt)^(−(n+1)/2) exp(−|x|²/(4t)),    t>0.

It has integral one, satisfies ∂_t H_t=ΔH_t
and H_s H_t=H_{s+t} by differentiation and
completing the square. For any fixed τ>0 use
H_τ D in place of D. This still satisfies
|ΔD|≤K D by positivity and commutation with Δ.
Commutation follows by two integrations by parts,
or in distributions since D and ΔD are in L².
The averaged function stays radial in the first
n coordinates. It is smooth with bounded
derivatives. At fixed transverse position all
derivatives also have finite L² norm in height
and depend smoothly in that norm on the transverse
position. Use the product Gaussian, Cauchy–Schwarz
in the transverse variables and the L¹ convolution
bound in height. These bounds also hold for
derivatives of H_{τ+t} D uniformly for t≥0, by
putting the extra convolution H_t on the initial
L² data. The disk integrals tend to the original
ones as τ decreases to zero by L² convergence.
Indeed translations are continuous in L² by
approximation by continuous functions of compact
support, and the Gaussian mass concentrates at zero.

Continue to write D for this regularized function.
For every fixed transverse position we claim

    ∫ D_z² dz ≤ K ∫ D² dz.                                 (2)

Since |∂_t H_t D|≤K H_t D, integrating in t gives

    exp(−Kt)D ≤ H_t D ≤ exp(Kt)D.

Define a nonnegative function for t>0 by

    q_t=exp(−Kt) H_t(KD−ΔD) = −∂_t [exp(−Kt) H_t D].

Thus D=∫₀^∞ q_t dt. The term at infinity vanishes
by boundedness. This identity holds also in L²
of height with a height derivative by the bounds
above and exponential decay. For h≥0, integration
by parts and the lower Gaussian bound give

    ∫₀^∞ exp(−ht) q_t dt
      = D−h ∫₀^∞ exp(−(K+h)t) H_t D dt
      ≤ [2K/(2K+h)] D.                                    (3)

At the chosen transverse position q_t is the
one-dimensional Gaussian convolution G_t * b_t
in height, with b_t≥0 obtained by the transverse
average and the exponential factor. Use ⟨ , ⟩
for the height inner product. For s,t>0,

    ⟨∂z q_t,∂z q_s⟩ ≤ ⟨q_t,q_s⟩/[2(t+s)].

Indeed the product of the differentiated kernels
integrates to −G″_{t+s} at the height difference,
by integration by parts and convolution. This is
at most G_{t+s}/[2(t+s)] pointwise. The factors
b_t and b_s are nonnegative and in L². These
convolutions are justified by integrable Gaussian
derivatives.

Integrate the inequality in s,t. The left side
is absolutely integrable by the derivative bounds
on q_t. On the right use nonnegative integrands
and 1/(t+s)=∫₀^∞ exp(−h(t+s)) dh. By (3),

    ∫ D_z² dz ≤ (1/2) ∫₀^∞ [2K/(2K+h)]² dh · ∫ D² dz
              = K ∫ D² dz.

This proves (2) with no dimension factor.

## Compare the disk totals

For the regularized function let

    E(ρ)=∫ [D_ρ²−D_z²] dz,     L_n=∂ρρ+(n−1)∂ρ/ρ.

Evenness gives E(0)≤0. Integrating by parts in
height, valid by the stated L² derivative bounds,
and completing the square gives for ρ>0

    E′ = 2 ∫ D_ρ [ΔD−(n−1)D_ρ/ρ] dz
       ≤ ρ K² J(ρ)/[2(n−1)].

Now

    L_n J = 2∫ [D ΔD+D_ρ²+D_z²] dz.

Use (2) and D_ρ² integrated as E plus the integral
of D_z². With J₊(ρ)=max_{0≤s≤ρ} J(s), this gives

    −2KJ ≤ L_n J ≤ 6KJ + K²ρ² J₊(ρ)/[2(n−1)].             (4)

Assume KR²≤n/8. For p(ρ)=exp(cρ²),

    L_n p / p = 2nc+4c²ρ².

Taking c=−2K/n gives at most −2K throughout
[0,R]. Thus J/p is nondecreasing. Indeed

    [ρ^(n−1)(J′p−Jp′)]′=ρ^(n−1)(p L_n J−J L_n p)

is nonnegative and the bracket vanishes at zero.
Hence J₊(ρ)≤exp(1/4) J(ρ)≤(4/3)J(ρ), using
exp(x)≤1/(1−x) for 0≤x<1 by the series. The
last term of (4) is then at most KJ since
n≥2. Taking c=7K/(2n) gives L_n p≥7Kp and
J/p nonincreasing. In sum, for 0≤r≤s≤R,

    |log(J(s)/J(r))| ≤ 7K(s²−r²)/(2n).

For any 0<a≤b≤R write S(b)/b^n as the integral
of 2π t^(n−1) J(bt) over 0≤t≤1, and similarly
for a. Integrating the last comparisons yields

    |log(S(b)/S(a)) − n log(b/a)| ≤ 7K(b²−a²)/(2n).       (5)

Only now let τ decrease to zero. The same bound
holds for the original disk totals, which are
positive. With a=R/2 and b=R this proves (1).
Allowing both 10% errors multiplies the ideal
ratio by a factor between 1/2 and 2 strictly,
since exp(21/64)·11/9 ≤ (64/43)·11/9 < 2.
Consecutive values of 2^n differ by a factor
of four. This proves the rule.

## Additional errors in the image

The previous result uses the true center and
no spatial blur. Consider a separate model in
which intensity can move at most a distance e
before counting. This includes using a displaced
center, assigning a pixel's total to its center,
or smearing each point by nonnegative weights
of total one supported within distance e.
For simultaneous displacements add the bounds.
A long tail outside the allowed distance needs
its own estimate. With this movement the total
at radius r lies between S(r−e) and S(r+e)
for r>e, by disk inclusion.

For example suppose K≤3, l≤15 and R=1/4.
Take e≤1/1024, which is 1/128 of the inner
radius. We predict the rule still works, with
the same independent 10% reading errors. Indeed
K(R+e)²≤19/100≤n/8. Apply (5) to the largest
and smallest possible pairs of radii. Relative
to the ideal ratio the geometric factor is
bounded in both directions by

    [(1+1/256)/(1−1/128)]^n = (1+3/254)^n.

The absolute log error is therefore at most

    (7/2)(19/100)/n + 3n/254 + 2/9 < 2/3 < log 2.

For the first strict inequality check n=2 and
n=32 and use convexity between them. For the
last integrate 2/(1−s²) over [0,1/3]. The
prior bound on l matters for this tolerance.

## Exact challenges before scoring

Use standard Python integers and fractions. No
pilots or input tables. Use the [profiles of
357](../357-bright/PLAN.md#exact-profiles-for-testing-both-methods)
for l=0,…,15. Either sign of m gives the same
image. In particular, with p=l+1 and y=(ρ/32)²,

    A=(ρ/16)^l / [8(1+y)^p (1+z²)].

The prescribed background there gives K=3.
This tests the v equation only. Integrating
the intensity in height gives the image

    I(ρ)=(π/128)(ρ/16)^(2l)/(1+y)^(2p).

Use the same inner radius a=1/8 and outer radius
R=1/4 for all profiles. Check the rational margins
in (1), (4), (5), the movement bound and both
values of n at its endpoints. The analytic
height inequality requires proof review.

### Centered apertures and a photon budget

Put P_l(r)=S(r)/S(∞), the fraction of total light
inside the centered disk. Substitute t=y/(1+y)
in the radial integral. With u=r²/(32²+r²),

    P_l(r) = ∫₀ᵘ t^l(1−t)^l dt / ∫₀¹ t^l(1−t)^l dt.

Expand the integrand in the driver. In the checker
use the sum over j=l+1,…,2l+1 of

    binom(2l+1,j) u^j (1−u)^(2l+1−j).

It agrees by differentiation, since the derivative
telescopes to a constant times u^l(1−u)^l and
the endpoint values are zero and one.

Predict the centered rule passes with ±10% errors
for every l. Require both fractions strictly
between zero and one and increasing in radius.
Test their ratio divided by 4^(l+1), multiplying
by 9/11 for the lower bound and 11/9 for the
upper. Require strict inclusion in (1/2,2).

For a separate measure of cost, assume T photons
land independently with probabilities proportional
to image intensity. Use the same photons in both
disk totals, with perfect positions and no other
errors. For either fraction P the disk count has
mean TP and variance TP(1−P). Chebyshev's inequality
and addition of the failure probabilities give
at least 99% success for

    T = ⌈20000 / P_l(a)⌉.

Each relative error exceeds 10% with probability
at most 100/(TP). Independence between the two
disk counts is unnecessary. The exposure budget
here is specific to the profile and is only
sufficient. We count photons over the **whole**
image. At a fixed budget of 10¹² photons the
probability of even one in the outer disk is at
most 10¹² P_l(R) by a union bound.

In `signals.csv` store l, both fractions, the
clean ratio divided by 4^(l+1), T and
min(1,10¹² P_l(R)). Predict T≤10¹² only at
l=0. Predict the last upper bound is below 1%
exactly for l≥3. Check the ceiling by adjacent
integer inequalities.

### Movement and a deliberately displaced center

First use the disk inclusion rule for e=1/1024
with ±10% errors. Compute lower and upper bounds
on the ratio divided by 4^(l+1) by pairing
R−e with a+e and R+e with a−e, respectively.
Again use factors 9/11 and 11/9. Predict the
entire interval lies strictly inside (1/2,2)
for every l.

Separately move the center by b=a/4, using exact
totals and no blur. For a disk of radius r at
that shift, integrate just the power of radius in
I first. In complex image coordinates,

    M_l(r,b)=(1/π) ∫_{|x|≤r} |x+b|^(2l) d²x
            = Σ_{j=0}^l binom(l,j)² b^(2l−2j) r^(2j+2)/(j+1).

The driver uses this formula by expanding the
l-th powers of x+b and its conjugate. Only equal
exponents of x and its conjugate survive angular
averaging. The checker expands
(s²+b²+2bs cos θ)^l with s=|x|, using zero for
the mean of odd cosine powers and binom(2j,j)/4^j
for power 2j by the exponential expansion.

With the common image factor π²/(128·16^(2l))
removed, a shifted disk total is between

    M_l(r,b) / [1+((r+b)/32)²]^(2p)    and    M_l(r,b).

Divide the bounds outwards as before and normalize
by 4^(l+1). Predict that for l≤4 the interval
lies strictly in (1/2,2), while for every l≥5
it lies strictly below 1/2. Thus the deliberately
displaced center would give too small a count in
these latter cases even at perfect precision.

In `offsets.csv` store l and both successive
pairs of normalized lower and upper bounds. Save
each table in order of increasing l as integers
and reduced fractions. Independently compare
every field and both counts of 16 rows. Report
missed forecasts separately. Any disagreement
or unresolved comparison leaves the affected
result open.
