# 364 · What if the camera keeps every photon?

The two disks in [361](../361-disks/) can be very
dark. A better camera could use the entire picture.
Can it always count the turns with a fixed number
of photons if it knows the two possible clouds?

## Predictions

We predict **no**, even with perfect positions
in all three dimensions, equal total brightness
and a common bound K=3 in the wave equation.
Our pair has three and four turns respectively.
The cloud width L can grow arbitrarily large
compared to a core scale b.

* With a fair choice of cloud and T independent
  photons the best decision needs order (L/b)²
  photons for any fixed accuracy strictly between
  50% and 100%. We give finite bounds first.
* We predict a unique leading constant at each
  fixed accuracy, specified by an integral. We
  also give the sharp rate for very high accuracy.
* We compare that rate with the best one from
  two disk totals, and with the actual ratio rule
  of 361. Enlarging the disks can help one of
  these rules while breaking the other.

The model gives T positions, no other information
about which label was drawn. The density is
proportional to brightness. The observer knows
both complete profiles and all settings. We put
no limit on computation. The results concern
this sampling law. They do not address sensors
that can read the phase or the other field.

## Two smooth waves under the same bounds

Take m=3 or 4, L≥b≥8, and use radius r from
the known axis, azimuth φ and height z. Put

    a=(b/L)²,    y=r²/L²,    u=y/(a+y),
    Z_p=∫₀^∞ u^p dy/(1+y)²,
    H_m(r)=[r/√(b²+r²)]^m/(1+r²/L²),   f(z)=1/(1+z²),
    A_m=H_m f/(8 L √Z_m),     V_m=A_m exp(imφ).

The letter u here is a radial coordinate. As in
[357](../357-bright/PLAN.md#exact-profiles-for-testing-both-methods),
take ω=3/4 and g=9/2 in the undamped equation
for v=exp(iωt)V_m. Prescribe the background
intensity B separately for each wave. The
background need not solve its own equation.

The phase times r^m is a Cartesian polynomial.
The profiles are smooth, positive in magnitude
off the axis, with finite mass and gradient
energy by their decay. Since u≥1/2 on y≥1,
Z_m≥1/32 and A_m≤1/8. Both integrals of A_m²
are exactly π²/128 using ∫ f² dz=π/2.

Write L_m=∂rr+∂r/r−m²/r². Differentiation gives

    G = L_m H_m/H_m
      = −[2m(m+1)b²+m²r²]/(b²+r²)²
        −4mb²/[(b²+r²)(L²+r²)] + 4(r²−L²)/(r²+L²)².

Indeed the log derivative of the first radial
factor is mb²/[r(b²+r²)]. The three terms come
from this factor alone, the cross term and the
last factor alone. Thus |G|≤[2m(m+1)+4m+4]/b²≤1.
Take

    F=−G−f″/f,     B=1+(ω²−1−16A_m²−F)/g.

Since |f″/f|≤2 we have |F|≤3 and 0<B<2.
This gives ΔV_m+F V_m=0 everywhere, by continuity
at the axis. All the assumptions of 361 hold.

## The best decision with every position

The azimuth is uniform and the height density
is proportional to f², independent of the radius
and identical for both labels. The only useful
coordinate is y. Its density is

    p_m(y)=u^m/[Z_m (1+y)²].

Use label four when

    ∏_{i=1}^T u_i > (Z₄/Z₃)^T,

and three for the reverse inequality. Either
answer works on a tie. Indeed at each tuple
of positions choosing the larger joint density
minimizes the error. Thus the minimum error e_T
is half the integral of the lesser joint density.

### Bounds that hold at any width

Write A=∫√(p₃p₄)=Z_{7/2}/√(Z₃Z₄), the affinity.
It is strictly between zero and one by positivity
and Cauchy–Schwarz with distinct densities. For T
photons the affinity is A^T by independence. Then

    (1−√(1−A^(2T)))/2 ≤ e_T ≤ A^T/2.                       (1)

The lesser density is at most the geometric mean.
For the lower bound write the absolute difference
as the absolute difference of square roots times
their sum. Cauchy–Schwarz bounds its integral by
2√(1−A^(2T)). This proves (1) by subtraction.

For 0<ε<1/2 let T_ε be the smallest T with
e_T≤ε. It follows that

    ⌈log(4ε(1−ε))/(2 log A)⌉ ≤ T_ε ≤ ⌈log(2ε)/log A⌉.     (2)

All logarithms are natural.

### The scale of the affinity

Hereafter take a→0. Substituting u for y gives

    dy/(1+y)² = a du/[1−(1−a)u]²,    0<u<1.

For fixed real or complex p with real part at
least three, Z_p=1+O_p(a log(1/a)), using
|1−u^p|≤|p|(1−u) and direct integration. We use
u^p=exp(p log u). The square of the difference
of the two unnormalized square roots integrates to

    Z₃+Z₄−2Z_{7/2}
      = a ∫₀¹ u³(1−√u)²/[1−(1−a)u]² du.

After dividing by a the integrand is bounded by
its limit u³/(1+√u)². The integral of this limit
is 14 log 2−289/30 by substituting t=√u and
integrating 2t⁷/(1+t)² by parts. Subtracting
(√Z₃−√Z₄)² costs o(a). Hence

    1−A ∼ a H,       H=7 log 2−289/60>0.                  (3)

By (2), T_ε=Θ(1/a) for every fixed ε. This
already proves the obstruction to a universal
photon count. The refinements below concern the
constants and the information lost by the disks.

## A sharp rate for high accuracy

For 0≤Re s≤1 define

    ℓ=log(p₄/p₃)=log u + log(Z₃/Z₄),
    A_s=∫ p₃ exp(sℓ) = Z_{3+s}/(Z₃^(1−s) Z₄^s),
    C_s=∫₀¹ u³[(1−s)+su−u^s]/(1−u)² du.

Then A_s=1−a C_s+o(a) for fixed s, uniformly
on the real interval [0,1]. Indeed replace the
denominator by (1−s)Z₃+sZ₄. The error is
O_s(a² log²(1/a)) by Taylor's formula at (1,1).
Subtract the numerator and divide by a. The
remaining integrand for C_s has denominator
[1−(1−a)u]² in place of (1−u)². It converges
by domination. The bracket vanishes quadratically
at one with bounded second derivative nearby,
and is bounded near zero. These bounds can be
taken uniform over real 0≤s≤1. Thus C_{1/2}=H.

We predict in the joint limit a→0 and Ta→∞,

    −log e_T / (Ta) → C_* = max_{0≤s≤1} C_s.               (4)

Here is a proof that also applies to the disk
counts below. For real s the density proportional
to p₃ exp(sℓ) has

    E_s ℓ² = O(a)

uniformly on [0,1]. Indeed log²(Z₃/Z₄)=o(a).
The contribution from log²u before normalization
is bounded by a times the finite integral of
u³ log²u/(1−u)². The normalizing Z_{3+s} tends
uniformly to one. Differentiation under the
integral for A_s follows from the same integrable
bounds for each a.

Choose s minimizing A_s on the interval. Since
A₀=A₁=1 and A_{1/2}<1, this is an interior
minimum, so E_s ℓ=0. Write S for the sum of ℓ
over the T positions. Using this density for
each independent draw,

    e_T = A_s^T E_s min(exp(−s S),exp((1−s)S))/2.

The minimum is at most one and at least exp(−|S|).
With probability at least 1/2 we have |S|≤c√(Ta)
for a fixed c by the variance estimate. Thus
the negative log of the expectation is O(1+√(Ta)).
The uniform expansion proves (4).

### Enclosing the full rate

Expand 1/(1−u)² as a positive series in the
integral for real s. The bracket is nonnegative
by concavity of u^s. Integrating term by term
and combining the three fractions gives

    C_s = s(1−s) Σ_{k≥1} k/[(k+3)(k+4)(k+3+s)].

Comparing each term with its value at s=1/2,

    H ≤ C_* ≤ 1.01 H.

Indeed for s≥1/2 each ratio is at most one.
For s<1/2 it is at most 18s(1−s)/(4+s)<1.01
by a quadratic with negative discriminant.
This short interval suffices for our efficiency
comparisons.

## An exact constant at each fixed accuracy

For any τ≥0 take Ta→τ as a→0. Then

    e_T → e(τ)
        = (1/(4π)) ∫_ℝ Re exp(−τ C_{1/2+it})/(1/4+t²) dt. (5)

To see this, express the lesser joint density
as the geometric mean times exp(−|S|/2). We use

    exp(−|x|/2)=(1/(2π)) ∫_ℝ exp(itx)/(1/4+t²) dt.

Indeed integrating exp(−|y|/2−ity) in y gives
1/(1/4+t²). First insert exp(−δt²) in the
displayed integral with δ>0 and interchange the
two integrations. The inner Gaussian integral
divided by 2π is exp(−(x−y)²/(4δ))/√(4πδ).
This follows by differentiating in x and
integrating by parts in t, starting at x=y.
The resulting average tends to exp(−|x|/2)
by continuity and concentration at x. On the
original side the integrable denominator allows
dominated convergence.

Consequently the exact finite error is the
integral in (5) with A_{1/2+it}^T in place
of the exponential. The interchanges and limit
are justified by |A_{1/2+it}|≤A≤1 and the
integrability just used. This proves (5) and
continuity in τ. The function starts at 1/2,
is nonincreasing since one can ignore samples,
and tends to zero by (1) and (3).

### Why the decrease is strict

Fix τ>0 and add T′ independent photons with
T′a→δ>0. Let S′ be their sum of log ratios.
Denote expectation under label m by E^(m).
We first show that under label three the first
batch has S in [0,B₀] with probability bounded
below for some fixed B₀.

Indeed under label four,

    −2 log A ≤ E^(4) ℓ ≤ E^(4)(exp(ℓ)−1)
              = Var^(3)(u)/(E^(3)u)² = O(a).

For the first inequality use Jensen on exp(−ℓ/2).
For the last use E^(3)(1−u)²=O(a) by the change
of variables and E^(3)u=Z₄/Z₃→1. By (3) the
mean of S under four stays bounded below by a
positive constant and the second moment stays
bounded above by the earlier moment estimate and
independence. The part above B₀ contributes at
most that second moment divided by B₀ to the
mean. Taking B₀ large gives positive probability
bounded away from zero in [0,B₀]. The label
three probability there is at least exp(−B₀)
times this probability.

For the extra batch under label three, one very
small u suffices to push the sum down. At fixed
0<v<exp(−B₀−3) the probability p of u≤v satisfies

    p/a → ∫₀ᵛ u³/(1−u)² du > 0.

Require also the sum over the rest of the extra
batch to be ≤1. Its exponential has expectation
one, so this second event has probability at
least 1−exp(−1) independently of that photon.
By subtracting pairwise intersections the chance
of at least one such photon is at least

    T′p (1−exp(−1)) − (T′p)²/2.

For sufficiently small fixed v this stays
positive and bounded away from zero, and implies
S′<−B₀−1 since log(Z₃/Z₄)→0.

Under label three twice the original error is
the mean of min(1,exp S). Replacing S by S+S′
cannot increase this conditional mean at any S
since E^(3) exp S′=1. For S in [0,B₀] the
conditional mean drops by at least 1−exp(−1)
times the last event's probability. Hence
e(τ+δ)<e(τ). At τ=0 use (1) directly.

It follows that for every fixed 0<ε<1/2,

    T_ε ∼ τ_ε/a,    e(τ_ε)=ε,

with a unique τ_ε. Indeed bracket it by any
two positive arguments on either side and use
(5) at integer exposures rounded to those
scales. We do not need numerical integration
of (5) for the finite checks.

## How much does keeping only two disk counts cost?

Take outer radius R=ρ b and inner radius R/2
centered on the axis. We also know T. Thus we
know the separate counts in the inner disk I,
the surrounding annulus J and the exterior.
In w=r²/b² use the intervals [0,ρ²/4] and
(ρ²/4,ρ²]. For each cell i=I,J set

    λ_{m,i}=∫_i [w/(1+w)]^m dw.

Its probability under label m is a λ_{m,i}+o(a)
by y=aw. The exterior gets the remaining
probability. At fixed Ta→τ these counts in I,J
converge jointly to independent Poisson variables
with means τλ_{m,i}. Indeed for any fixed counts
insert these probabilities in the multinomial
formula. The falling factorial times the powers
of a gives the matching powers of τ, and the
exterior factor tends to exp(−τ Σ_i λ_{m,i}).
The limiting probabilities sum to one.

### Optimal use of these counts

Return to a→0, Ta→∞ as in (4). For each cell
write x_i=λ_{3,i}, y_i=λ_{4,i}, so 0<y_i<x_i.
Then the optimal error from the counts alone
has the same limit in (4) with C_* replaced by

    D_* = max_{0≤s≤1} D_s,
    D_s = Σ_i [(1−s)x_i + s y_i − x_i^(1−s) y_i^s].

Indeed the three category probabilities replace
the densities. The product likelihood depends
only on the counts. Expanding the exterior
contribution gives 1−a Σ_i [(1−s)x_i+s y_i]+o(a)
and the two others contribute the geometric
terms times a up to o(a). The expansions are
uniform by positivity of the limiting coefficients.
The log ratio on the exterior is O(a) and on the
other two categories stays bounded with total
probability O(a) under every tilted law. This
gives the required moment bound for the proof
of (4). Using fewer observations cannot improve
the best decision, hence D_*≤C_*.

### Keep the original ratio comparison

The original rule in 361 separates three and
four turns at a ratio of 512. Give the nearer
of these two labels on its logarithmic scale,
choosing four if the annulus has more than 511
times the inner count, three for less and tossing
a fair coin at equality. This also specifies
the answer at zero inner count. Large choices
of ρ here go beyond the radius guarantee of 361.

For each m write x=λ_{m,I}, y=λ_{m,J}.
If y<511x under three and y>511x under four,
the error rate in (4) for this rule is

    B_* = min_m [x+y−512 x (y/(511x))^(511/512)].           (6)

Otherwise B_*=0. To verify the statement let
X be −511 on I, 1 on J and 0 elsewhere. The
decision uses the sign of its sum. At fixed s,

    E exp(sX)=1+a b(s)+o(a),
    b(s)=x(exp(−511s)−1)+y(exp(s)−1).

The same expansion holds for the derivatives,
dropping the constant one. The minimum of b is
at s₀=log(511x/y)/512 and −b(s₀) equals the
bracket in (6). When the mean has the correct
strict limiting sign after division by a, use
the exponential at s₀ on the error event. It
is at least one there, giving a lower bound of
−b(s₀) on the limiting negative log rate.

For the reverse take s just beyond s₀ so b′(s)
has the wrong sign for the true label. Multiply
each probability by exp(sX) and normalize. Under
this new law the sum divided by Ta tends in
probability to b′(s), since the mean per photon
is a b′(s)+o(a) and the variance is O(a).
Restrict to a small interval about b′(s) entirely
on the wrong side. Undo the change of law there,
multiplying by (E exp(sX))^T exp(−s Σ X).
Taking the interval arbitrarily small bounds
the upper rate by s b′(s)−b(s). Let s→s₀.
The same argument works if b′(0)=0, giving
zero rate. If already strictly on the wrong side,
the conditional error tends to one. Finally the
average error has the smaller of the two rates.
Thus 0≤B_*≤D_*.

## Exact challenges before scoring

Use b=8. No pilots, input tables or random draws.
Use standard Python with integers and rational
enclosures, at least 128 fractional bits in
computations with radicals and series. Round
outward whenever bounding denominators. Tighten
uncertain bounds before reporting. Compare every
field and both row counts independently. Keep
all missed predictions. Any remaining uncertainty
or disagreement leaves the affected result open.
The limiting arguments including (5) require review
of the proof.

Check the radial identity for both m by clearing
the factors r², (b²+r²)², (L²+r²)² in the log
derivative calculation. For each L tested below
the result is polynomial in r² of degree at most
five. Check the coefficients directly in the driver
and verify at six positive arguments in the checker.
Check the numerical bounds for A_m, G, f″/f, B,
the rational integral coefficients in H and the
quadratic discriminant for C_*.

### Exposures at finite widths

Take L/b=2,4,8,16,32,64 in order and ε=1/100.
In `exposures.csv` save the width ratio, Z₃,
Z_{7/2}, Z₄, A and (1−A)/a, these last five
rounded down in trillionths. Then save the two
integer bounds in (2). Require six rows.

* Driver. For d=1−a substitute t=√u and use
  integration by parts,

      Z_p=1−2ap J_{2p+1},   J_i=∫₀¹ t^i/(1−dt²) dt.

  Use J₀=atanh(√d)/√d, J₁=−log(a)/(2d)
  and J_i=(J_{i−2}−1/(i−1))/d. Use
  atanh x=log((1+x)/(1−x))/2.
* Checker. Expand the squared denominator in
  the integral after substituting u. Sum

      a Σ_{k≥1} k d^(k−1)/(k+p).

  The tail after k=K is at most d^K.
  Check the ceilings independently by comparing
  powers A^(2T) and A^T at the two proposed
  endpoints and adjacent integers against the
  corresponding rational thresholds.

For logs in the driver take out powers of two
and sum log x=2 Σ_{k≥0} z^(2k+1)/(2k+1) with
z=(x−1)/(x+1), obtained by integrating a
geometric series. Bound the absolute tail by
the first omitted term in absolute value divided
by 1−z². For log 2 in the checker use instead
Σ_{k≥1} 2^(−k)/k and the geometric tail.

Require 0<Z₄<Z_{7/2}<Z₃<1, 0<A<1 and strictly
ordered positive exposure bounds. Predict that
each of the bounds multiplied by a decreases
strictly at every step. At L/b=64 predict each
scaled bound within 25% of its limit from
(2) and (3), using −log A∼aH. Check this last
comparison independently by exponentiation or
the series for −log(1−x).

### Which two disks work best?

Take outer radius in units of b,

    ρ=1/32,1/8,1/4,1/2,1,2,4,8.

The first pair reproduces the radii 1/8,1/4 of
361. All comparisons here concern rates in the
joint limit of (4), with each ρ held fixed.
To enclose D_* take

    d₀ = max_{k=0,…,256} D_{k/256},
    d₁ = d₀ + Σ_i x_i log²(x_i/y_i)/(8·256²).

Indeed the sum in the correction bounds |D″_s|
before division. At the maximizing s the slope
vanishes since D is positive inside and zero at
the endpoints. Take a grid point within 1/512
and use Taylor's formula. Hence d₀≤D_*≤d₁.

In `apertures.csv` store ρ as a reduced fraction
and the following integers in units of 10⁻²⁴.
Save λ_{3,I},λ_{3,J},λ_{4,I},λ_{4,J},d₀,d₁,B_*
in order. Round d₁ up and the others down.
Require eight rows. Compare using the unrounded
bounds.

* Driver. Expand (1−1/(1+w))^m before integrating.
  Compute the geometric terms on the grid by
  repeated square roots of products at neighboring
  points starting with x_i and y_i. Use square
  roots also in (6). Use integer square roots
  for all enclosures.
* Checker. Substitute u=w/(1+w) and integrate
  u^m/(1−u)² by expanding the denominator. With
  upper endpoint v<1, the omitted positive terms
  beyond k=K in Σ_{k≥1} k v^(m+k)/(m+k) total
  at most v^(m+K+1)/(1−v). Subtract the lower
  endpoint integral. Compute fractional powers
  by logs and exponentials, for instance reduce
  log arguments to [1,2] and sum
  −log(1−z)=Σ_{k≥1} z^k/k with z=1−1/x.
  For exponentials halve the argument to absolute
  value below 1/2 then square back. Use twice
  the first omitted term for the absolute Taylor
  tail there. Equivalently use integer powers
  and bisection for the fractional powers.

Require positive d₀, d₁>d₀ and B_* between zero
and d₁. Predict the following.

1. At ρ=1/32 even d₁ is below 10⁻⁹ H. Thus
   even the best use of these small disks would
   lose more than a billionfold in the rate.
2. B_* is positive precisely for ρ≤1/2 among
   these settings. At each of these radii
   predict B_* below d₀/2.
3. At ρ=4 predict d₀ above all other tested
   d₁ and above 1.01 H/2. Thus the best tested
   pair would retain more than half the full rate
   if used with the correct decision. We make
   no optimality claim over untested radii.
