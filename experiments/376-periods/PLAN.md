# 376 · Which dips start to move first?

[373](../373-span/) found the one growing
motion of a one-turn dip on its own ring.
Copy the whole wave onto a ring twice as long.
Does the fastest motion push both dips the
same way, or does one deepen as the other
fills in? What changes on a still longer ring?

## Predictions

Take a smooth stationary field Q with positive,
nonconstant length R=|Q| and positive current j.
Use the damped wave

    U_tt+γU_t=U_xx+(1−|U|²)U,       γ>0.

Let T be the least period of R. Over one such
cell let the phase of Q advance by Φ. Use any
positive integer m with mΦ a multiple of 2π
and close the ring after m cells. The wave
has m dips. One example repeats the dip of
[355](../355-dip/) with T=8π and Φ=2π.

* Predict **2m−1 growing motions**, counting
  real dimension. Apart from phase and spatial
  shifts there are no neutral directions.
* On two cells the fastest motion always
  pushes the two minimum lengths in opposite
  directions. We give all three growth rates
  exactly. For the 8π cell the fastest two
  are so close that, at damping 1/2, their
  ratio of growing amplitudes takes over a
  million time units to double.
* The same alternating motion is available
  for every even m. We predict it **need not
  grow fastest**. Near a uniform wave on a
  particular branch even a six-cell ring has
  a faster motion that repeats every three
  cells.

These claims concern the linearized equation
at the stationary field. Comparing two pure
growing solutions assumes both are excited.
We give no conclusion about which dip in a
nonlinear trajectory first reaches zero, or
how many turns the wave ultimately loses.

## Count all growing directions

Write Q=R exp(iθ), θ′=j/R². Use the real
two-component operator of 373,

    M X=−X″+(R²−1)X+2(Q·X)Q.

A negative eigenvalue −y gives one growing
and one decaying time dependence in the
damped wave. The growing exponent is

    λ(y)=(√(γ²+4y)−γ)/2=2y/(γ+√(γ²+4y)).

It increases strictly with y. Positive
eigenvalues give decay and zero gives a
constant and a decaying part. We use the
usual spectral decomposition of this
self-adjoint operator. For example, add a
large positive constant to the periodic
Laplacian with the minus sign. Its inverse
is compact by the Fourier series, and a
bounded symmetric matrix potential preserves
self-adjointness and compact resolvent by
the convergent inverse series at a sufficiently
large shift. The quadratic form has domain H¹.

### Move with the base phase

Use two **real** coordinates u,v for a
variation X=exp(iθ)(u+i R v). The map is
invertible on H¹ and on L² because R is
positive on the ring. Expand the form of M.
Since R″=j²/R³+(R²−1)R, integration by parts
gives

    ∫ [u′²+(3R²−1+θ′²)u² + 4Rθ′u v′+R²v′²]
      = ∫ [u′²+(3R²−1−3j²/R⁴)u²
                    + R²(v′+2ju/R³)²].                     (1)

One way to see the first line is to vary
(R+τu)exp(iθ+iτv) to second order in τ.
The stationary first derivative makes second
derivatives of the path irrelevant. Differentiate
the energy density

    [(R′+τu′)²+(R+τu)²(θ′+τv′)²]/2
                         + [1−(R+τu)²]²/4

twice and set τ=0. Use approximation for H¹.

The coefficients in these coordinates have
period T. Complexify the real pair (u,v),
allowing **both** entries to be complex.
Use squared magnitudes in the last line of
(1). A shift by T has eigenvalues ζ with
ζ^m=1. The finite Fourier sum in cell number
splits the form and the norm into orthogonal
parts with

    (u,v)(x+T)=ζ (u,v)(x).

Indeed the sum of a nonconstant m-th root
of unity over its m powers is zero. The
norm from X has density |u|²+R²|v|² in
these coordinates. Negative and zero
dimensions add over the parts. The complex
dimension in the complexification equals
the original real dimension since real and
imaginary parts of eigenvectors solve the
same real equations. Opposite phases pair
up in a real solution.

### The motions identical in every cell

At ζ=1 we use [Gallay and Hărăguş,
Proposition 3.2](https://www-fourier.univ-grenoble-alpes.fr/~gallay/nls-big.pdf#page=16).
Their defocusing profile W solves our
stationary equation. A positive nonconstant
periodic radius gives an interior orbit
of their radial energy well. Indeed the
potential j²/(2R²)+R²/2−R⁴/4 has two distinct
turning points around a minimum, both simple
by uniqueness of the ODE, and the orbit
cannot reach the bounding maximum in finite
time. Choose the initial point at the longest
arrow and fix its phase to match their W.

In [their variables](https://www-fourier.univ-grenoble-alpes.fr/~gallay/nls-big.pdf#page=14)
write W=exp(ipx)Q₀(2kx) with k=π/T and
p=Φ/T. Factoring out exp(ipx) from the
variation and rescaling gives periodic
coordinates on [0,2π] when ζ=1. Indeed
θ−px is periodic. This replaces ∂x by
2k∂z+ip and gives exactly their Hessian.
They prove one simple negative eigenvalue
and two zeros, the remaining spectrum
positive. The zero directions are iQ and
Q′, independent because R varies. We use
their spatial result only.

### Every other phase adds two

Fix ζ≠1. On one cell the derivative maps
v with v(T)=ζv(0) bijectively from H¹ with
this condition onto L². Indeed to prescribe
v′=b choose v(0)=∫₀ᵀ b/(ζ−1). This inverse
is bounded for fixed ζ. Hence we may use
u and the new coordinate b=v′+2ju/R³
independently in (1). The b term is positive
definite. Negative and zero dimensions of
the form reduce to those of the scalar operator

    L=−∂xx+3R²−1−3j²/R⁴

with u(T)=ζu(0) and u′(T)=ζu′(0). The
derivative boundary condition for the operator
follows by integration by parts against all
test functions with the value condition.
This reduction preserves the numbers of
negative and zero directions. Eigenvalues
need the original norm as well.

We have L R′=0 by differentiating the
radial equation. For the scalar zero equation
the map of (u(0),u′(0)) to (u(T),u′(T))
has determinant one by the constant
Wronskian. One eigenvalue is one by R′,
so both are one. Thus there is no zero
mode at ζ≠1.

Put a minimum at zero. The radius increases
strictly to the maximum at T/2 and returns
along the same path. There is exactly one
turning point of each kind per cell by
uniqueness, reflection and minimality of T.
On either open half cell R′ never vanishes.
If u vanishes at the ends of a half cell
the scalar form there is nonnegative. For
smooth u supported inside, integration by
parts gives the integral of
|R′|² |(u/R′)′|² by L R′=0. Nonnegativity
extends by density to zero endpoint data.
Imposing u(0)=u(T/2)=0 costs two dimensions
and gives precisely such data on both halves.
Thus there are at most two negatives.

For the reverse inequality, restrict R′ to
each half separately, extending by zero on
the other. Both functions lie in the form
domain and their span has form identically
zero by integration by parts. Since the
operator has no kernel, the projection of
that two-dimensional space on the negative
eigenspace must be injective. Otherwise a
nonzero vector there would have strictly
positive form. This proves exactly two
negatives in every such part.

Summing gives 1+2(m−1)=2m−1 negatives
and two zeros on the entire ring.

## The modes that alternate

As in [373](../373-span/PLAN.md#two-fields-on-the-exact-ring)
write ρ=R² and use

    ρ′²=2(ρ−A)(ρ−B)(ρ−C),
    A=min ρ < B=max ρ < C,      A+B+C=2,      ABC=2j².

These follow for the present family by the
same radial energy integral. All three roots
are distinct because the amplitude varies
and the period is finite.

Choose X from A,B,C. In this section X is
a root. Call the other two roots Y<Z. Set

    H=(Y+Z)/2,      D=(Z−Y)/2,
    s=−1 if X=A and +1 otherwise,      f²=s(X−ρ),
    V=f Q,     W=(iQ′+(j/X)Q)/f.

For X=C use f>0 as before. For X=A,B take a
**signed** square root, changing sign at each
zero. These zeros of f² occur at the minima
for A or the maxima for B, one per period.
Every zero is quadratic by the radial equation
with simple roots. Locally f² is the squared
distance from the extremum times a smooth
positive function by Taylor's formula, so f
is smooth with a simple zero. At that point
Q′=i(j/X)Q. Hence the numerator of W also
vanishes and the quotient extends smoothly.
In the coordinates of (1) both fields have
ζ=−1. They are periodic on the full ring
exactly when m is even.

Here the **variation** reverses relative to
the base frame. For a repeated one-turn dip
the base field itself is periodic in a cell.
[Doudoulakis](https://arxiv.org/pdf/hep-th/0404146#page=1)
studies an antiperiodic condition on the
base fields of the Goldstone model.

### The two columns for every root

The operator preserves the span again.
In the ordered pair V,W its matrix is

    [ 3H    −3sj/X ]
    [ 2sj    −H    ].                                      (2)

Indeed away from zeros the logarithmic
derivative of f is −ρ′/[2(X−ρ)]. Thus
f″/f=ρ−H and (1/f)″/(1/f) has the same
formula as in 373 with X in place of C,

    (3X/2−1)−(X−Y)(X−Z)/(X−ρ).

The identities used there hold with permuted
roots. In particular

    2|Q′|²−2j²/X=(X−ρ)(2H−ρ).

With T₀=iQ′+(j/X)Q the same product rules
give

    M(fQ)/f = 3H Q + 2j T₀/(X−ρ),
    f M(T₀/f) = −(3j/X)(X−ρ)Q − H T₀.

Use X−ρ=sf² to get (2). The fields are
independent as before and continuity includes
the zeros of f.

Define for 0<u<v

    S(u,v)=√(u²−uv+v²),
    F(u,v)=S(u,v)−(u+v)/2
          =3(v−u)²/[4(S(u,v)+(u+v)/2)].

The matrix has trace 2H and determinant −3D².
Its negative eigenvalue −y_X has magnitude
and eigenfield

    y_X=F(Y,Z),      P_X=−r V−s W,
    r=(H−y_X)/(2j)=3j/[X(3H+y_X)].                          (3)

Indeed S(Y,Z)²=H²+3D² and
(H−y_X)(3H+y_X)=3YZ. The function F(u,v)
decreases strictly in u and increases strictly
in v. Differentiate and compare 2u−v and
2v−u with S. The differences of squares
are 3u(u−v)<0 and 3v(v−u)>0 respectively.
Hence

    y_B=F(A,C)>y_A=F(B,C),       y_B>y_C=F(A,B).

Thus for even m both negative eigenvalues in
the alternating part are accounted for by A
and B. For m=2 the only other negative one
comes from C. Its rate is smaller than that
from B for every γ>0.

At the first minimum choose Q(0)=√A and
f(0)>0 for X=B. Then

    P_B(0)=f(0)[j/(√A B)−r√A] > 0

because 3A<3H+y_B. In the moving frame the
sign alternates at successive minima. These
are radial displacements and give the
first-order changes of the minimum lengths
since R′=0 and R″>0 there. For C the same
sign occurs at all minima. The mode from A
has zero radial component there. Indeed f=0
and T₀′=iQ″+(j/A)Q′ is tangential, so W is
tangential at its removable singularity.

### Two nearby rates and one very slow one

For the 8π cell of 355 use δ=C−B from 373.
Even without a precise value of δ we can
bound the difference by taking out that factor,

    y_B−y_C = δ[(B+C−A)/(S(A,C)+S(A,B))−1/2],
    λ(y_B)−λ(y_C) = 2(y_B−y_C) /
        [√(γ²+4y_B)+√(γ²+4y_C)].                            (4)

The ratio of the two pure growing amplitudes
doubles in log(2) divided by this last gap.
The slow eigenvalue y_A has size proportional
to δ² by the last expression for F. We use
this expression to avoid subtracting nearly
equal square roots.

## A different winner on longer rings

First produce nonconstant waves close to a
specific uniform one. Write

    A=h−e,       B=h+e,       C=2−2h,       j=√(ABC/2)

for h near 3/5 and small e>0. Solve the radial
equation starting at √A with zero derivative.
The first integral gives the two simple turns
at A and B. Reflection repeats the solution
and θ′=j/ρ gives the field. Substitute
ρ=h−e cos t on the increasing leg. Then

    T=√2 ∫₀^π dt /√(C−ρ),
    Φ=√2 j ∫₀^π dt /(ρ√(C−ρ)).

These extend smoothly through e=0 since the
denominators stay positive. At e=0 they give

    T=√2 π/√(2−3h),      Φ=T√(1−h).

The phase is 2π at h=3/5 with nonzero h
derivative, since (1−h)/(2−3h) has derivative
1/(2−3h)². By the implicit function theorem
there is a smooth choice h(e) near zero with
Φ=2π. These are one-turn cells, corresponding
to the m=n=1 bifurcation of [Brihaye and
Tomaras, equation (20)](https://arxiv.org/pdf/hep-th/9810061#page=5).
Their length parameter is T/(2π)→√(5/2).
Here m will count copies of the cell.

### Compare the limiting spatial eigenvalues

The uniform limit has radius √(3/5), phase
gradient q=√(2/5) and cell length 2π/q.
Keep m fixed and take m copies. In the base
phase frame use the two physical components
of the variation, u and Rv in (1). At e=0
the Fourier block at frequency w=ℓq/m is

    [ w²+6/5     2iqw ]
    [ −2iqw       w²  ].

This follows by replacing ∂x with ∂x+iq in
M before splitting into the two components.
The larger eigenvalue is positive. The
smaller one is

    E(x)=(2x+3−√(9+16x))/5,      x=(ℓ/m)².                 (5)

It is negative exactly for 0<x<1. There
are 2m−2 negative and three zero directions
at the limit, the zeros from ℓ=0,±m. For
small positive e we gain one growing direction
and have two zeros as proved above. Indeed
the root C formula gives y_C→0.

For any fixed translation phase the bottom
eigenvalue converges to its uniform value.
To see this rescale x to keep the cell length
fixed, preserving the norm by a constant
factor. In physical components the derivative
in the kinetic term is the rescaled derivative
plus rotation at rate θ′. We have T→2π/q,
R→√(3/5) and θ′→q uniformly. Thus the
quadratic forms differ by at most o(1) times
the squared H¹ norm on the same domain.
Unit vectors with form bounded above have
bounded H¹ norm uniformly because the potential
is bounded and the rotation rate is bounded.
Compare the two minima by inserting minimizing
vectors for each into the other form. This
also shows a strict gap separating any set of
best phases from the others persists for
sufficiently small e.

### Why alternation loses

E decreases up to x=7/16 and increases
thereafter. For x₂>x₁,

    E(x₂)<E(x₁)  exactly when
    √(9+16x₂)+√(9+16x₁)<8.                                (6)

Subtract and rationalize to get this criterion,
with equality at eight. An alternating mode
requires ℓ/m to be a half-integer, and its
lowest limiting value is E(1/4). At m=2
this is the overall minimum. For **every
fixed even m≥4** take ℓ=m/2+1. Its ratio
ℓ/m lies in (1/2,3/4]. Now √13+√18<8,
so it beats the alternating sector strictly.
By the preceding continuity argument this
persists on nearby nonconstant waves.

For m=6 the winning positive frequency index
is four. Its phase under a cell shift is
exp(4πi/3). Together with the conjugate it
produces real motions repeating every three
cells. This is strictly faster than alternating
on two cells. These comparisons concern
the branch near its uniform end. We do not
classify the winning phase on rings with
more than two copies of the particular 8π
dip of 355.

## Checks and challenges before scoring

Use standard Python, integers and fractions.
No pilots or input tables. Check every field,
order and both row counts. Keep all misses,
including equality in any strict forecast.
A disagreement or unresolved comparison leaves
the affected conclusion open. The dimension
argument, smooth extension, branch construction
and convergence need proof review.

### Identities

Check the square completion in (1), treating
θ′ as independent and the phase variable as
R v′ in that algebraic check. For (2) use
the two columns already derived in 373 as
identities in the roots with X in place of C.
Check the two sign factors by multiplying the
new V and W coefficients back by f or 1/f
and using f²=s(X−ρ), for each s=±1.
Verify trace and determinant, (3) and the
two eigenvector equations with 2j²=XYZ,
2jr=H−y_X and y_X²=3D²−2Hy_X. Test the two
differences of squares in the monotonicity
argument and the subtraction of squares in
(4). Also verify the trace and determinant
of the limiting Fourier matrix using q²=2/5,
w²=2x/5 and the two signed square roots in
(5), as well as √13+√18<8.

Use polynomial coefficients for these identities
in the driver. Use X=2−Y−Z, clearing denominators
and substituting squares before comparing.
The checker can use the resulting identities
on an integer grid of five distinct values for
each independent variable, since the degree
in any single variable is at most four. Test
each sign separately.

### Rates of the three known modes

Use the following bounds from [373](../373-span/)
as given,

    k ∈ [151566170,151566898]/2³⁰,    δ ∈ [10⁻⁷,10⁻⁶],
    A=2k²,      B=1−k²−δ/2,      C=1−k²+δ/2.

Use interval arithmetic on positive products
and quotients, with opposite endpoints for
subtraction and division. Keep exact fractions
except where rounding is specified. Each square
root in the **rate calculation** is rounded
outward to multiples of 10⁻³⁰ on both ends,
retaining any exact endpoint.

* Calculate S(u,v) from u²−uv+v² with the
  stated interval operations. For y_B and y_C
  subtract (u+v)/2. For y_A take
  3δ²/[4(S(B,C)+(B+C)/2)].
* Calculate the eigenvalue gap by (4) with
  B+C−A evaluated as written. Check A<B
  with separated brackets, δ>0 and positivity
  of all radicands and y and gap brackets.
  The known δ supplies C>B even if their
  intervals overlap.
* For γ=2^i, i=−6,…,6 in order, compute all
  three rate brackets using the quotient
  2y/(γ+√(γ²+4y)) and compute the rate gap
  by (4). Use the resulting positive endpoints
  for the bounds on the doubling time. Divide
  log(2) by the upper gap endpoint for the
  lower time, and vice versa for the upper.

In `bands.csv` store 13 rows. Save i and the
lower and upper bounds for each of

    y_A, y_B, y_C, y_B−y_C,
    λ(y_A), λ(y_B), λ(y_C), λ(y_B)−λ(y_C)

in this order as integers rounded outward
in units of 10⁻²¹. Finish with the lower and
upper time bounds rounded outward to whole
time units. Test the following on the stored
bounds and require positive ordered intervals.

Predict y_A below 4·10⁻¹³ and the lower
eigenvalue gap bound above 100,000 times
the upper bound on y_A. At every damping
predict the two separately computed faster
rate intervals overlap even though the direct
rate gap has a positive lower bound. Predict
both time bounds increase strictly with i.
At γ=1/2 predict the bracket strictly inside
(1,900,000,21,000,000).

Use integer square roots in the driver and
bisection with squared comparisons in the
checker. For log(2) use the two series of
[367](../367-extent/PLAN.md#challenges-before-scoring)
in the same order, with at least 160 fractional
bits and the same tail bounds. Tighten unclear
comparisons. Verify the outward integer times
by testing adjacent multiples of the gap
endpoint against log(2).

### Which phase wins near the uniform end?

Take m=1,…,64 in order. For m≥2 find all
positive indices ℓ minimizing E((ℓ/m)²)
among 1,…,m−1. Keep any ties. The complex
phase represented by the least winning index
has order m/gcd(m,ℓ). This is the number of
cells required for that moving-frame pattern
to repeat. Compare with the alternate phase
when m is even.

The driver scans the indices using (6).
Compare sums of square roots by two squarings
after checking signs. For the checker use
the monotonicity on either side of 7/16
to restrict the comparison to the two
nearest bracketing indices within the range,
or the only one there. Compare −E by
substitution in its quadratic

    25z²+10(2x+3)z+4x(x−1)=0.

For example subtract the two quadratics to
obtain a linear expression at one root.
Evaluate its sign by comparing the positive
root against a rational threshold with the
same quadratic. Check the rounded value of
−E by signs at adjacent grid points, including
exact equality. For this table the driver
can use the radical formula directly with
integer square roots on a sufficiently fine
grid or exact squared comparisons.

In `counts.csv` save 64 rows. Include m, the
negative and zero dimensions for nonconstant
waves, the negative and zero dimensions for
the uniform limit, the least winning index,
number of winners, order of the corresponding
phase, the magnitude −E rounded down as an
integer in trillionths, and a flag for an
alternating winner. Use 1 for yes, 0 for no.
At m=1 use zero for all five fields after the
dimensions. Count negative and zero dimensions
by summing contributions over cell phases
and uniform Fourier indices in the driver.
The checker uses the proved formulas.

Require all best magnitudes positive when
m≥2. Require the alternating flag precisely
for m=2 and the stated index four and order
three at m=6. Predict one positive winning
index for every m≥2 in the table, always
the nearest integer to m√7/4. Compare the
nearest integer by squares, since the target
is irrational. Predict repeat order three
at every multiple of three through 30.
These are tests on the limiting Fourier
values. We give no explicit size of e at
which the same winning phases are guaranteed
on the nonconstant branch.
