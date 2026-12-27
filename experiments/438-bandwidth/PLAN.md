# 438 · How many averages does a very uneven wave need?

The first step average loses the
count on sufficiently uneven waves.
Adding a [second average](../432-harmonics/)
gives a larger safe range. Suppose
the speed variation can even grow
in proportion to the number of
samples. How many harmonics must we
measure then?

We predict both a logarithmic cost
and a smaller correction. The proof
uses closely related polynomials
twice. One estimates a missing mean
from the reports. The other lets
us move groups of steps while leaving
every report fixed.

## The proposed count

Use [432's instrument](../432-harmonics/PLAN.md#the-instrument)
on a unit wave of period one. The
number of turns is n=1,…,N where
N=M² for integral M≥4, and the
number of sites is J=4N. The
starting direction is unknown.
The speed in turns per lap is
n+f′>0 where f is real, C¹ of
period one with |f′|≤δ. Use

    a=2π/J,        δ=cJ,         t=2πc.

At J equally spaced sites let θ_j
be the actual angle turned on the
next cell, in radians. Then

    θ_j>0,      |θ_j−an|≤t,      mean θ_j=an.                 (1)

Take only the first d complex means

    R_l = mean exp(i l θ_j) + error_l,          1≤l≤d.

All means give each cell the same
weight. Each error may be any
complex number of magnitude at
most η_J. These errors apply to
the means themselves. Assume exact
sites, common wave and exact further
processing.

For either task, recovering n or
deciding whether n is prime, let
D_J denote the least d permitting
certainty for every input and
error. Count one as a nonprime.
Hold 0<c<3/4 fixed. Put

    b = min(t, π/4 + t/2),       ρ = cot²(b/4)>1.

Our main prediction with natural
logarithms is

    D_J = [log J − (1/2)log log J]/log ρ + O(1)                (2)

for exact reports and also if

    limsup J η_J log log J < π.

The bounded term may depend on c
and the strict error margin. In
particular we predict the same
leading and second terms for both
tasks. For any η_J=o(1/J) we predict
the leading term

    D_J ∼ log J / log ρ.                                      (3)

For each fixed relative increase
above that leading term, some fixed
positive error allowance of order
1/J suffices. We give no sharp
constant on that larger error scale.

The lower bound applies even with
exact reports and arbitrary decoding.
We ask about the first d consecutive
harmonics. Choosing other frequencies,
reading individual steps or adapting
the sites are different experiments.

### Why this width?

The steps lie within t of an, and
also in (0,π/2+t]. For small c the
first interval is shorter but its
center is unknown. We will estimate
that center first if needed. For
c≥1/4 use the second interval with
known center b. In the lower bound
a wave with n near N can have steps
nearly filling the chosen interval.
When b>π/2 we must account separately
for the fact that their mean cannot
exceed π/2.

## A polynomial for an arc

Use a half-width B in (0,π) and set

    S=sin²(B/2),        z(x)=1−(1−cos x)/S,
    R=2/S−1,            ρ_B=R+√(R²−1)=cot²(B/4).

Then |x|≤B gives −1≤z(x)≤1 and
z(π)=−R<−1. We will use B=b or
very near it. All bounds denoted
by O or by unspecified positive
constants below can be taken uniform
on a sufficiently small fixed closed
neighborhood of b inside (0,π).

Write T_k for the Chebyshev polynomial
with T_k(cos u)=cos(ku). Its
recurrence also gives T_k(cosh v)
= cosh(kv). Define

    Q_d(x)=(−1)^d T_d(z(x)),
    C_d=(1/π) ∫₀^π Q_d(x) dx.

On the chosen arc |Q_d|≤1. On
B≤x≤π the polynomial in cos x
increases from 1 to
(ρ_B^d+ρ_B^(−d))/2. In particular
C_d is positive for large d. More
precisely there are constants
c₁,c₂>0 with

    c₁ ρ_B^d/√d ≤ C_d ≤ (1/π) ∫₀^π |Q_d(x)| dx
                            ≤ c₂ ρ_B^d/√d                     (4)

for all sufficiently large d.

Indeed on the outer interval write
v(x)=arcosh(−z(x)), increasing from
zero to log ρ_B. Close to π,

    v(π)−v(x) = (π−x)²/[2S√(R²−1)] + O((π−x)⁴).

Hence the difference is between
positive multiples of (π−x)² near
π and bounded below by a positive
constant at fixed distance from π.
For the upper bound integrate the
resulting exponential, changing
variable to √d(π−x). For the lower
bound use just the final 1/√d
of the interval and subtract at most
one from the normalized integral for
the possible negative part elsewhere.
This argument also bounds the
integral of exp(dv) over [B,π] by
a constant times ρ_B^d/√d.

### Integrate to approximate the actual angle

Write

    Q_d(x)=C_d + Σ_{l=1}^d q_l cos(lx),
    P_d(x)=−Σ_{l=1}^d q_l sin(lx)/(l C_d).

For any d with C_d>0, integrating
1−P_d′=Q_d/C_d gives

    |x−P_d(x)| ≤ √S/(d C_d)          on |x|≤B.                (5)

To see the factor 1/d, use
x=2 arcsin(√S sin(u/2)) for x≥0.
On 0≤u≤π we have z(x)=cos u and

    dx/du = √S cos(u/2)/√(1−S sin²(u/2)).

This derivative decreases from √S
to zero, as seen by squaring.
Integrate cos(du) times this
derivative by parts up to the
desired endpoint. The boundary term
is at most the endpoint derivative
divided by d. The integral term
costs at most its total decrease
divided by d. This proves (5) by
oddness also on the other half.
With (4) the angle error is at most
a constant times 1/(√d ρ_B^d).

### Cost of measurement errors

Let W_d=Σ_{l=1}^d |q_l|/(l C_d).
The cosine coefficient bound from
the absolute integral gives

    |q_l|/C_d ≤ 2+4/C_d,

since the negative part has mean
at most one. A second bound comes
by integrating the coefficient by
parts. The total variation of Q_d
on [0,π] is at most 2d+ρ_B^d,
by the d oscillations on [0,B]
and monotonicity on the rest.
Thus |q_l|/C_d=O(√d/l) by (4).
Use the first bound through ⌊√d⌋
and the second thereafter. As
Σ_{l≤k} 1/l≤1+log k and the tail
of Σ 1/l² beyond k is at most 1/k,

    W_d ≤ log d + O(1).                                       (6)

## A sufficient number of reports

For any center h supplied to the
calculation, estimate an by h plus
the mean of P_d(θ_j−h). Use the
imaginary part of R_l rotated by
−lh for each sine term. If all
|θ_j−h|≤B, the resulting error is
at most

    √S/(d C_d) + η_J W_d.                                     (7)

The bound allows h to depend on
the same reports, since rotations
preserve every error magnitude.
Below π/J, rounding in units a
gives n.

For c≥1/4 use h=B=b. For c<1/4
first take the longer fixed arc,
h=B=π/4+t/2. Form a preliminary
estimate with the first

    d₀=⌈C log log J⌉

reports, choosing C so that
C log ρ_B>2. For η_J=O(1/J),
(4)–(7) give error o(1/log J).
Now use that estimate as h and
B=b+1/log J in (7). By (1) the
step angles indeed fit that arc.
In both cases for d=O(log J),

    d log ρ_B = d log ρ + O(1).

Take d the ceiling of the main
expression in (2), plus a sufficiently
large fixed integer. This eventually
includes d₀ where needed. Then
√d ρ_B^d is at least any desired
fixed multiple of J by increasing
the integer. Since log d equals
log log J plus a bounded term, (6)
and the strict margin in (2) allow
(7) to be made less than π/J for
all sufficiently large J. This
proves the upper bound in (2).

### Accepting larger errors

Fix ε>0 and take

    d=⌈(1+ε) log J / log ρ⌉.

Choose a small fixed γ>0 with
B=b+2γ<π and (1+ε) log ρ_B>log ρ.
Use the same center h as above,
so all |θ_j−h|≤b+γ for large J.

Replace P_d(x) by its average over
x+s for −γ≤s≤γ. Each shifted
argument lies in [−B,B], and x+s
averages to x. Thus the first error
term in (7) still works and is o(1/J).
This averaging is done on the
coefficients alone. It multiplies
the lth sine weight by sin(lγ)/(lγ).
By the first bound before (6), the
new absolute weight sum is eventually

    ≤ (3/γ) Σ_{l≥1} 1/l² ≤ 6/γ.

Thus η_J≤πγ/(12J) suffices. This
also gives the upper bound in (3)
by taking each ε in turn when
η_J=o(1/J).

## Move steps without changing their reports

The lower bound must work with
**exact means and exactly J steps**.
Consider a group of m identical
steps for each of k=d+1 positive
angles u₁,…,u_k in (0,B). Allow
these angles to move with parameter
s from 0 to π. We want

    m Σ_i (u_i(s)−u_i(0)) = s,
    Σ_i sin(l u_i(s)) = Σ_i sin(l u_i(0))      for l=1,…,d.     (8)

The paired negative angles used
later will ensure that the real
parts agree as well. First we give
a way to achieve (8) provided

    m ≥ C ρ_B^k/√k                                            (9)

with a fixed sufficiently large C,
uniform in B near b and for all
large k. It is important to get the
factor 1/√k here.

### An exact differential equation

Write z_i=z(u_i). Start with the
k simple roots of T_k as the z_i,
and let L_i be the degree k−1
Lagrange polynomials of the current
nodes, with L_i(z_j)=1 for i=j
and zero otherwise. Use the linear
functional

    A(g)=(1/π) ∫₀^π g(z(x)) dx.

Move by the equation

    du_i/ds=A(L_i)/m.                                         (10)

The right side is smooth as long
as the nodes are distinct. By
interpolation Σ_i A(L_i)=1, and

    Σ_i cos(l u_i) A(L_i) = (1/π) ∫₀^π cos(lx) dx = 0

for 1≤l≤d, since cos(lx) is a
degree l polynomial in z(x).
This proves the desired derivatives
in (8). We must keep the nodes
apart until π.

### Track the polynomial of the moving nodes

Write Q(z)=2^(k−1)∏_i(z−z_i),
so Q starts as T_k. Use the sup
norm on [−1,1]. Work while

    ‖Q−T_k‖∞≤1/4.                                             (11)

This forces one root strictly
between each pair of consecutive
extrema of T_k, by their signs.
All roots are simple and inside
(−1,1).

We need a derivative estimate.
Any real trigonometric polynomial
F of degree k has sup derivative
at most k times its sup norm.
Here is a direct proof. With norm
one, if |F′|>k at a point, choose
a sine of frequency k and amplitude
1+ε matching F there, with derivative
of the same sign and

    (1+ε)k<|F′|.

At the 2k extrema of this sine
the difference F minus the sine
alternates in sign. Between the
two extrema containing the chosen
point the difference crosses zero
there in the direction opposite to
the signs required at the ends of
that interval. This forces two extra
zeros besides the obligatory one
per interval. That is impossible
since multiplying the difference
by exp(ikx) gives a nonzero
polynomial in exp(ix) of degree
at most 2k.

Apply this estimate to
Q(cos α)−cos(kα). At z_i=cos α_i
with 0<α_i<π we have
|cos(kα_i)|≤1/4. Consequently

    |Q′(z_i)| sin α_i ≥ k(√(15/16)−1/4) > k/2.                (12)

Let I interpolate any function g
at these k nodes. If g(cos α) has
sup norm and Lipschitz constant at
most D on [0,π], then

    ‖I g‖∞ ≤ (1+5π/2)D.                                       (13)

Indeed subtract g(z) from the
interpolant at z=cos α and use
Σ_i L_i(z)=1. The ith summand is

    [g(z_i)−g(z)] Q(z) / [(z−z_i) Q′(z_i)].

Its magnitude is at most 5πD/(2k)
by (11)–(12) and

    |cos α−cos α_i| ≥ |α−α_i| sin α_i / π.

The last inequality follows by
the product of two sines, using
concavity for sin((α+α_i)/2).
At a node the estimate is immediate.
This is where cancellation in the
interpolation avoids paying an
extra factor growing with k.

### Bound the change of Q

At the moving roots

    dz_i/ds=−H(z_i) du_i/ds,
    H(z)=√[(1−z)(R+z)].

This uses sin u_i/S=H(z_i).
The partial derivative ∂Q/∂s
at fixed z has degree at most k−1
because the leading coefficient is
fixed. Evaluate it at each z_i by
differentiating Q(z_i)=0. By (10),

    (∂Q/∂s)(z_i)
      = (1/m) H(z_i) A(Q(z)/(z−z_i)).

The quotient uses its removable
value at z=z_i. Interpolating gives

    ∂Q/∂s = (1/(πm)) ∫₀^π I[g_x] dx,
    g_x(z_i) = H(z_i) Q(w)/(w−z_i),       w=z(x).             (14)

For w≤−1−κ, with small fixed κ>0,
apply (13) to H(z)/(w−z), then
multiply by Q(w). Indeed H(cos α)
is √2 sin(α/2)√(R+cos α), with
bounded first derivative, and the
denominator stays away from zero.
Thus ‖I[g_x]‖∞≤C |Q(w)|. Here and
below C may change between bounds.

From (11) the cosine coefficients
of Q(cos α) are at most 5/2 in
absolute value by integration.
Thus Q(w) is a sum of these multiples
of T_j(w), 0≤j≤k. At w≤−1−κ
the geometric sum gives

    |Q(w)|≤C exp(k arcosh(−w)).

By the estimate after (4) this
part of the integral in (14) costs
at most C ρ_B^k/√k before division
by πm.

On the remaining interval −1−κ≤w≤1
use the rough bound

    |Q′(w)| ≤ C k³ ρ₀^k,        ρ₀=exp(arcosh(1+κ)).

Indeed |T_j′|≤j² on [−1,1] by
|sin(jα)|≤j sin α there in angular
coordinates. At −cosh v the derivative
has magnitude j sinh(jv)/sinh v
for j≥1, at most j² exp(jv) by
the geometric sum. For the norms
of L_i on [−1,1] the same derivative
argument there gives ‖Q′‖∞≤Ck³.
By (12) and the mean value theorem
‖L_i‖∞≤Ck². Also Q(z_i)=0, so
|g_x(z_i)|≤C k³ ρ₀^k. Interpolation
by direct summation thus costs at
most C k⁶ ρ₀^k on this region.
Choose κ so that ρ₀ is strictly
below all ρ_B in the neighborhood.
This last contribution is then
o(ρ_B^k/√k), uniformly.

Combining the two estimates,

    ‖∂Q/∂s‖∞ ≤ C ρ_B^k/(m√k).

Choose the constant in (9) large
enough that integration to s=π
costs less than 1/8. This improves
(11) strictly. For each fixed k the
roots then stay away from the endpoints
of their respective intervals between
extrema, by continuity of T_k.
They remain in a compact set of
separated nodes inside the arc.
Ordinary continuation for the smooth
finite system (10) reaches π.
This proves (8)–(9).

## Place the two counts on the allowed arc

Take d to be the floor of the main
expression of (2) minus a sufficiently
large fixed integer, and put

    k=d+1,    m=⌊J/(8k)⌋,     B=b−1/log J.

As before d log ρ_B=d log ρ+O(1).
Thus √k ρ_B^k can be kept below
any desired small fixed multiple
of J by choosing the integer large
enough. Since m is asymptotic to
J/(8k), (9) holds eventually.

We need an odd prime p within N^(3/4)
of N from below. For all large N
this follows from [Thorner and Zaman,
Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1),
with modulus two, odd class, x=N,
h=N^(3/4), ε=1/12. There is no
nontrivial character modulo two.
Thus their λ is one, θ=7/12,
h≥N^(θ+ε) and the relative error
tends to zero since the denominator
in the exponential is o(log N).
The sum of log primes in this
interval is positive. N=M² itself
is composite. In particular p+1
is an even nonprime in range.

Set

    h₀=a(p+1/2)=π/2+O(J^(−1/4)).
    h=h₀ for c<1/4,       h=b for c≥1/4.

Use the following two groups of m
steps for each i, with u_i from (8),

| Count | First m | Second m |
| ---: | --- | --- |
| p | h−u_i(π) | h+u_i(0) |
| p+1 | h+u_i(π) | h−u_i(0) |

Write q=2km/J≤1/4. Fill the remaining
J−2km cells on both waves with the
common angle

    h_f=(h₀−qh)/(1−q).

The sums are Jh₀−π and Jh₀+π by
(8), giving the correct means.
For each harmonic l≤d the paired
sums after rotation by −lh are
conjugates. They are real by (8).
The fillers agree term by term.
Thus every report agrees exactly.

Check the position of every step.

* For c<1/4 the common center and
  filler are h₀. Since t<π/2 and
  h₀ tends to π/2, h₀−B>0 eventually.
  Deviations from either steady
  step are at most B+π/J<t.
* For c≥1/4 the paired cells lie in

      (1/log J, π/2+t−1/log J).

  Both steady angles are at most
  π/2≤t and differ from π/2 by
  O(J^(−1/4)). This gives positive
  steps strictly within both budgets
  for large J. Because h₀≤b<π and
  q≤1/4, the filler is at most h₀
  and bounded below by a positive
  constant, also strictly inside.
  The filler resolves the mismatch
  between the arc center b and the
  required mean near π/2.

In either case the strict cell
bounds and [428's interpolation](../428-neighbors/PLAN.md#which-step-lists-are-possible)
give waves of continuous positive
speed with precisely these steps.
The two counts defeat every decoder
at this d, hence also at every
smaller d. This proves the lower
bounds for (2) and (3).

## Precision, work and endpoints

Use [432's accounting](../432-harmonics/PLAN.md#counting-the-measurements).
For d means use J sites, J complex
conjugations, dJ complex products,
d(J−1) additions and d scalings.
Read d complex numbers. The result
(2) holds, for example, with errors
of magnitude 1/(J log log J).
Using a per-coordinate tolerance
of 1/(2J log log J) suffices, about
log₂ J+log₂(log log J) fractional
bits plus a bounded amount. At any
fixed relative increase above the
leading term the simpler order 1/J
per coordinate suffices with a small
enough constant. Exact processing
is granted after those readings.
From the count one can still use
arithmetic or a stored list to get
the label.

The polynomial can be prepared by
the recurrence of T_j applied to
the list of complex exponentials
in x. Since z(x) has frequencies
0, ±1, this uses O(d²) scalar
operations for the coefficients.
The unnormalized polynomials can
reach order ρ_B^d over a full
circle. The normalized coefficients
q_l/C_d stay bounded by the estimates
before (6). The estimation step
uses O(d) rotations and weighted
terms, with the preliminary estimate
reusing the same reports where needed.
We make no precision guarantee for
a particular coefficient-generation
algorithm. Reading the original J
arrow angles separately permits
[constant angular precision](../432-harmonics/PLAN.md#two-alternatives-with-the-same-sites)
at fixed c<3/4.

At c=0 the wave is steady. One
exact first report suffices.
For c>3/4 even all the sampled
arrows may agree at counts 2 and
N by [432](../432-harmonics/PLAN.md#when-even-the-original-sampled-arrows-can-coincide).
At c=3/4 that study gives failure
for every positive disk allowance
on any finite vector of reports.
With zero error we can improve its
sufficient number of reports from J
to J/2. Indeed write v_j=exp(iθ_j).
The product of all v_j equals one.
In

    ∏_j (1−v_j z)=Σ_{m=0}^J p_m z^m

one therefore has p_{J−m}=conjugate(p_m)
by taking complementary subsets and
using even J. As in 432 logarithmic
differentiation determines p_m from
the first m reports. So J/2 reports
give the polynomial and all the
angles in (0,2π], with multiplicities.
We make no minimality claim at this
endpoint.

## Finite comparisons before scoring

Use two standalone standard Python
programs, exact fractions and integer
bounds, one CPU, no pilots or input
tables. Use the [grids from 432](../432-harmonics/witnesses.csv)
in order,

| M | N | J | p | Prior d₀ |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 100 | 400 | 97 | 14 |
| 20 | 400 | 1,600 | 397 | 16 |
| 40 | 1,600 | 6,400 | 1,597 | 18 |
| 80 | 6,400 | 25,600 | 6,397 | 21 |

Here p is the largest prime below
N. Prior d₀ denotes 432's sufficient
order at c=1/4 with tolerance
π/(4J H_{d₀}) and harmonic sum
H_{d₀}. This d₀ is unrelated to
the preliminary estimate above.
The old sufficient orders are those
of [432's binomial rule](../432-harmonics/PLAN.md#eight-pairs-of-bounds).
We will compare that proof with
(5) on the same grids.

### Which sufficient order works?

Test three speed allowances in
order. The chosen arc is the one
used for the final estimate.

| Case | c | B | S |
| ---: | ---: | ---: | ---: |
| 1 | 1/12 | arccos(4/5) | 1/10 |
| 2 | 1/4 | π/2 | 1/2 |
| 3 | 5/12 | 2π/3 | 3/4 |

In each case take η_J=e/J for
e=0 and 1/4. In case 1 use the
principal argument of R₁ for h.
Here t=π/6. After rotation by −an
the imaginary part has magnitude
at most t³/6+η_J since the true
step deviations sum to zero. The
real part is at least √3/2−η_J.
Their ratio bound is below 1/10
even at J=400. Thus |h−an|<1/10
without wrap and t+1/10<B. Check
the latter by bounding the cosine
from below by 1−(t+1/10)²/2.
In cases 2 and 3 use h=B.

For every d from 1 to 32 require
C_d>0 and compute W_d exactly.
Test

    J √S/(d C_d) + e W_d < π                                  (15)

and identify the first passing
order, requiring at least one pass
at every design. Compare exact
positive squares after checking
the sign of π−e W_d. Resolve all
comparisons strictly. We ask only
for the first success of (15).
The true minimum need not equal
that sufficient order.

In `weights.csv` give 96 rows in
case then d order with columns

    case d Cn Cd Wn Wd

for C_d and W_d in reduced fractions,
each denominator positive. Verify
q_l has sign (−1)^l and check

    C_d + Σ q_l = (−1)^d,
    C_d + Σ (−1)^l q_l = T_d(2/S−1).

For the sign, −z(x)=(1/S−1)+
cos(x+π)/S. For h=1/S>1,
T_d((h−1)+h cos u) has all positive
cosine coefficients through d.
Indeed expand at cos u with increment
(h−1)(1+cos u). Each derivative
of T_d there has nonnegative cosine
coefficients. Differentiating T_l
in its polynomial variable gives
l sin(lu)/sin u, a sum of exponentials
with positive coefficients by the
geometric sum. Repetition preserves
nonnegativity. Products also preserve
it, and the term with derivative d
is strictly positive at each required
frequency.

### A finite collision test at c=1/4

Here h=a(p+1/2), t=π/2. Use
d=1,…,5 and k=d+1. The same
interpolation in (10) works in
the variable z=cos u, with A now
the average over z=cos x for
0≤x≤π. We need no large-k
assumptions for this test. Use
k centers and boxes

    z_i=(i+1/2)/k,       h₁=1/(6k),      0≤i<k,
    z_i⁻=z_i−h₁,         z_i⁺=z_i+h₁.

These boxes are disjoint inside
(0,1). Require 1/(3k)>π/2−h
and 1/(3k)>π/J. Then in any box
u=arccos z≤π/2−1/(3k)<h since
sin x≤x. Hence h±u are positive
and strictly within t of both
steady steps since |h−ap| and
|h−a(p+1)| both equal π/J.

To bound |A(L_i)| throughout the
boxes set

    U_i=A(∏_{j≠i}(z_j⁺−z)),
    V_i=min_{w=z_i⁻,z_i⁺}
            ∏_{j<i}(w−z_j⁺) ∏_{j>i}(z_j⁻−w).

The absolute integral of the
Lagrange polynomial in the sense
|A(L_i)| is at most U_i/V_i.
In the numerator the odd powers of
cos x integrate to zero, and the
remaining terms are positive
and nondecreasing in each positive
node. The absolute denominator
product at w in the ith box is at
least the displayed product there.
Its logarithm is concave, so a
minimum occurs at one of the two
endpoints.

Use m_i identical steps per group
at i, with

    m_i=1+⌊π U_i/(h₁ V_i)⌋,      L_d=2Σ_i m_i.

Use (10) with m_i in place of m.
Multiplying by m_i in each term
of the sums still gives total angle
change s and zero change in each
sine sum. Since the cosine map is
1-Lipschitz and each angle moves
by at most π U_i/(m_i V_i)<h₁,
no node can leave its box by s=π.
Thus whenever L_d≤J the earlier
mirrored construction works with
J−L_d common fillers at h. This
gives an exact collision, hence
a **lower** bound d+1 on the
necessary order. It also works at
any larger c. Larger L_d says
nothing about necessity.

### orders.csv and forecasts

Give 24 rows in M, case, e order,
each increasing. Use integer fields

    M J case e4 d products prior L1 L2 L3 L4 L5 lower

Use e4=4e, the first sufficient d
from (15), products=dJ and prior
equal to d₀ at case 2, zero otherwise.
Compare d₀ to 432's table above
and require 2^d₀>J(2d₀+1) with
all smaller positive integers failing.
Check d₀ suffices for a disk error
π/(4J H_{d₀}) in that study by its
binomial inequality. This old
allowance need not cover e=1/4.
Use zero in L1,…,L5 at case 1,
and the five L_d above in both
other cases. Give lower=1 plus
the greatest tested order fitting
the site budget in those two cases,
taking the greatest as zero if none
fit. Give lower=1 at case 1 as
no readings cannot separate counts.
Always require lower≤d.

Predict the following for the saved
costs.

* At c=1/4 even the larger of the
  two sufficient orders is strictly
  below half of d₀ on each grid.
  At J=400 predict both are four.
* At every J and e the sufficient
  orders increase strictly across
  the three cases. At each J and
  case expect the larger error to
  cost at most one extra harmonic.
* The L_d increase strictly. At
  c=1/4 predict the largest order
  fitting this collision construction
  at successive sizes is 1,1,2,3.
  Predict at least one unclassified
  order between failure and success
  there on every grid at each e.

These are forecasts for particular
bounds. We will leave their gap
open. Comparing these finite integers
alone cannot certify (2).

### Two independent routes

Use exact fractions and [428's two
π bounds](../428-neighbors/PLAN.md#two-calculation-routes)
with 128 arctangent terms each
and the first omitted term. All
strict comparisons with π must
resolve. Check each m_i by both
adjacent integer comparisons. Use
the elementary bound √3>1.7 for
the preliminary center. Check the
prime choices by the two classroom
lists of [432](../432-harmonics/PLAN.md#independent-calculations)
within each 1,…,N.

* In the driver form the trigonometric
  polynomials as Laurent coefficient
  lists in exp(ix). Starting with
  1 and −z(x), use
  Q_{d+1}=−2z Q_d−Q_{d−1}.
  Read the constant term and
  double the positive-frequency
  coefficients to get the q_l.
  Evaluate T_d(R) by the scalar
  recurrence. Form U_i by multiplying
  out a polynomial and using
  A(z^(2j))=binom(2j,j)/4^j,
  directly from the exponential
  expansion. Use V_i as displayed.
* In the checker build the polynomial
  T_d in its own variable first.
  Substitute −z(x) and use the
  power expansion of cos^k x into
  complex exponentials by binomial
  coefficients. For W_d check also
  the alternating sum with the
  expected signs. Evaluate T_d(R)
  by the even powers of √(R²−1)
  in (R+√(R²−1))^d. For the
  moving nodes enumerate all corners
  of the boxes to check both extrema
  separately. At each corner take
  the constant coefficient of
  ∏_{j≠i}(w_j−cos x) by convolution,
  with w_j the chosen endpoint.
  Minimize ∏_{j≠i}|w_i−w_j| over
  these corners for V_i.

Both programs check their own
controls. Check all headers, fields,
order, costs and forecasts by
default. Offer `--details` in the
checker for extra output. Preserve
all misses including ties on strict
predictions. Leave dependent claims
open on failed controls, unresolved
comparisons or disagreement. Aim
for seconds per calculation.
