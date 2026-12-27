# 607 · One receiver profile replaces three

**One launch is enough for analytic
carrier data.** We can put different
parts of the three tests from
[591](../591-phases/) on different
arcs of one receiver. If the
carrier has known finite bandwidth
we can instead use a single cosine
pattern and finitely many observation
sites. Both versions need ideal
time derivatives through order seven
at launch. This is separate from
the weak amplitude tests for smooth
data in [599](../599-fronts/).

## Observation

On the ring of length 96 let C
be real and v complex, with
U=C², I=|v|² and □=∂t²−∂x².
Read U with C initially equal to
a known positive profile G at rest.
Keep the fixed equations

    □C = (1−U−2I) C,
    □v = f v,    f = 1−2U−16I.

All following evaluations are at
launch. Write p=v_t, q=v_x,
X=q·q, Y=p·p, J=q·p using the
real plane dot product. From 591,

    D = □I/2 − f I = Y−X,
    D_t−f I_t = 2p·q_x−2q·p_x,
    R = D_tt−f(I_xx+I_tt)+f_x I_x−f_t I_t,
    R = B₀−4 f X,
    L = R_t+2 I_xt f_x−I_t f_xx
      = B₁ + f M + 8 J f_x − 4 X f_t.

Here B₀,B₁ and M are independent
of G. B₀ is given in 591. B₁ is the
derivative of B₀ obtained by using
p_t=q_x and q_t=p_x, keeping only
the terms independent of f. All
three are sums of products of two
initial carrier components and
their spatial derivatives.

## One patterned launch for analytic data

Choose a smooth G equal to 1 on
an open arc, 2 on another, and with
nonzero slope on a third. Smooth
steps with constant plateaus suffice.
Suppose two analytic launches agree
in the observed time derivatives of
U as functions of position.

On the first arc all those derivatives
are identical to the ones obtained
there with constant G=1 on the entire
ring. They are local expressions in
the initial spatial derivatives by
the equations. The corresponding
constant-profile records are analytic
in x and therefore agree everywhere
between the candidates. The same
argument with the second arc gives
the full G=2 records. We have used
analyticity of the two hypothetical
constant-profile records only. The
actual profile with plateaus is
smooth and need not be analytic.

Now 591 gives X,Y,M from those
two records. The sloped arc then
determines J there from the actual
third comparison, since the change
of f_x is −4GG′. Analyticity gives
J on the whole ring. The local Gram
argument of 591 identifies the data
up to one global orthogonal map of
the carrier plane. It uses analytic
continuation through zeros. When
v vanishes identically it instead
uses Y and

    8|p_x|² = 2 I_xxtt−I_tttt+8 f Y.

The price is reliance on exact
continuation. Smooth carriers with
separated supports can still defeat
all launch derivatives by
[588](../588-identity/).

## One analytic pattern and finitely many sites

Suppose the initial v,p contain
only Fourier indices |j|≤B. Write
z=exp(2π i x/96), λ=2π i/96.
Choose integer K>4B and

    G = 3+zᴷ+z⁻ᴷ.

Thus G≥1. The initial f has low
indices up to 2B and four isolated
high coefficients at ±K and ±2K,
of values −12 and −2 respectively.
Also f_t=−16I_t. In the formulas
for R,L every low product has
indices up to 4B. The high groups
are translates of envelopes with
indices up to 2B. Around ±2K the
translated groups are disjoint from
all others. Thus for |j|≤2B,

    R̂(2K+j) = 8 X̂(j),
    L̂(±2K+j) = −2 [M̂(j) ± 16 λ K Ĵ(j)].

Taking the difference of the last
two coefficients gives J, including
its sign. Then Y=D+X, completing the
same local Gram matrix with I,I_x/2
and I_t/2. Together with the
zero-v formula these determine
the launch up to O(2) as in 591.

### Sampling without resolving every raw harmonic

Use N=4K+4B+1 equally spaced sites.
At these sites even exact U derivatives
can contain frequencies too high to
interpolate directly. The following
order of operations avoids that
problem. Subscripts in this argument
denote ordinary time derivatives at
launch, with subscript zero for the
value.

Recover I₀,…,I₅ in sequence. Before
step r, all I derivatives of order
below r and all C derivatives through
r+1 are known as **full functions**
from preceding steps, starting with
G and zero. The receiver equation
gives Cᵣ₊₂ as a known function minus
2G Iᵣ. Thus Uᵣ₊₂ is a known function
minus 4G² Iᵣ. Subtract and divide
at the grid to get samples of Iᵣ.

Instead of interpolating each Iᵣ
directly, form the following functions
at the sites in successive steps.

| r | Interpolate | Maximum index magnitude |
|---|---|---|
| 0 | I | 2B |
| 1 | I_t | 2B |
| 2 | D | 2B |
| 3 | D_t−f I_t | 2B |
| 4 | R | 2K+2B |
| 5 | L | 2K+2B |

For r≥2 the function equals Iᵣ/2
plus terms using only lower I orders,
including their known spatial
derivatives. The bandwidth column
follows from the identities above.
The grid therefore determines each
function by Fourier interpolation.
Undo the known additions as full
functions to recover Iᵣ, then obtain
Cᵣ₊₂. This proves the induction.
In particular K=4B+1 gives 20B+5
sites. The argument proves sufficiency
without any claim of minimality.

## Checks, precision and costs

The [96 records](tests.csv) include
grids of 25, 45 and 65 sites. The
[driver](pattern.py) evolves integer
Laurent polynomials for v, its
conjugate and C by the Leibniz rule.
It then retains only cyclic sums
of receiver Fourier coefficients.
These sums are exactly what the
discrete Fourier transform of the
grid supplies. A cyclic inverse for
G implements pointwise division
without sampling irrational numbers.
All recovered modes of X,Y,2J match
direct products, as does |p_x|²
in the zero-v tests.

The test parameter λ takes eight
integer values. Form the formal
conjugate by reversing the initial
indices of the real coefficient
arrays, then differentiate both
fields by multiplying mode j by
λj. The test values themselves do
not describe physical waves. Each
order-r time derivative has degree
at most r in λ by the wave recurrence.
The measured identities through
order seven also have degree at most
seven before the final division by
λ. Thus equality at eight values
checks the coefficient identities
for these inputs at physical λ too.
The table's sums of squares are
checksums at the integer values.

Three or five raw orders exceeded
the grid band in every case. The
[checker](check.py) computes these
counts with ordinary Taylor series
in rescaled time, and recomputes
the target products from mode
pairs. In the [48 controls](controls.csv)
the K=4B cases all gave an estimate
seven times too large. At 2K−2B
the band shifted by K contributes
six times the intended term from
2K, since X has equal coefficients
at ±2B for this input. All 24
K=4B+1 comparisons worked. This
challenges the extraction formula
only. Other strategies could still
work at lower K.

Even the ideal protocol spends
energy. The receiver's initial
gradient contribution is
96(2πK/96)². For a limited noise
check, suppose **only** the seventh
derivative has pointwise errors at
most δ, all lower derivatives being
exact. Since G≥1 the error in L at
the sites is at most δ/8. Each
normalized Fourier coefficient then
has the same error bound. Taking
the two bands' difference bounds
the error in each J coefficient by
δ/(256 K |λ|). Errors in the lower
orders can also be differentiated
and amplified. Estimating a seventh
derivative from noisy samples a
time step h apart can amplify errors
as h⁻⁷. The launch record is ideal
data from one trajectory. There is
no guarantee for finitely many
noisy time samples.

This experiment follows the
question about what one trajectory
can show and the three profiles of
591. For reproduction use
`python3 pattern.py` and
`python3 check.py --details`.
