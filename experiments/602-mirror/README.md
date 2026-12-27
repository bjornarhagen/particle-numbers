# 602 · A perfect mirror has an even number of sites

**Every even length admits a perfect
linear mirror with fixed wells. No
odd length greater than one does.**
This reverses the entire list of
displacements **and** velocities at
one fixed time, up to a common sign.
Equal couplings fail at every length
above two. The full nonlinear equations
cannot realize this exact operation
on any open set of initial states.

Classical perfect transfer by tuning a
mechanical chain is well established.
See [Vaia's mirror chains](https://arxiv.org/abs/2008.01685)
and [Schérer, Vinet and Zhedanov](https://arxiv.org/abs/2110.01042).
Here we impose the fixed diagonal
from the receiver potential. That
extra constraint makes the squared
frequencies pair symmetrically. The
motivation was a proposed chain of
autonomous waves.

## Which motion is reversed?

Keep the real receiver equations of
[590](../590-echo/) on a **path**
of n≥2 sites. Each field is spatially
uniform. Set U_i=1−y_i² and let K
have zero diagonal, symmetric entries
k_i>0 between consecutive sites and
zero elsewhere. Write G=I−K and use
the potential per unit length

    V = Uᵀ G U/4,   y″ = diag(y) G U.

Require G positive definite. At all
ones, the small-displacement equation
is

    z″=−H z,    H=2G=2I−2K.

Let R reverse the order of coordinates.
For some common sign σ and T>0 the
target is z(T)=σR z(0) and
z′(T)=σR z′(0) for **every** initial
pair. This is spatial reversal. It
keeps the same sign convention on
velocities as on displacements. The
whole linear state repeats after 2T.
Nothing is reset or discarded.

## The parity obstruction

The target map must commute with the
linear generator, so RH=HR. Positive
couplings make H irreducible. The
eigenvector recurrence from site one
implies simple eigenvalues and nonzero
end components. Order the eigenvalues
λ₁<⋯<λₙ. Each eigenvector has definite
reflection parity. The parities are
in order (+,−,+,−,…).

For a quick check let P(x)=det(xI−H).
The corner of (xI−H)⁻¹ is the product
of the n−1 negative off-diagonals
divided by P(x), by cofactor expansion.
Its residue at λ_j equals the product
of end entries of the unit eigenvector.
Since P′(λ_j) has sign (−1)ⁿ⁻ʲ, the
residue has sign (−1)ʲ⁻¹, proving
the parity rule.

A harmonic mode can multiply both
initial coordinates by its prescribed
sign only if

    √λ_j T=πm_j,    (−1)^m_j=σ(−1)^(j−1).

Thus the m_j are increasing positive
integers with alternating parity.
Conjugating H by alternating site
signs gives 4I−H. Consequently

    λ_j+λ_{n+1−j}=4,
    m_j²+m_{n+1−j}²=C=(2T/π)².

For odd n the central pair gives
C=2m_center². The neighboring pair
has both indices of the other parity.
Modulo four one sum is zero and the
other two. This rules out odd n≥3.

### Uniform couplings

If all k_i=k, direct substitution of
the sine modes gives
λ_j=2−4k cos(jx) with x=π/(n+1).
Each λ_j would be rational since it
equals 4m_j²/C. For n≥4 the ratios
cos(3x)/cos x and cos(2x)/cos x
would therefore be rational. The
first gives rational cos²x, hence
rational cos(2x)≠0. The second then
forces rational 2cos x. But with

    P₀=2,   P₁=u,   P_{j+1}=u P_j−P_{j−1},

u=2cos x is a root of the monic
integer polynomial P_{n+1}+2. A
rational root would be an integer,
impossible strictly between 1 and 2.

## Constructing every even length

For n=2r set b=4(r+1)+1. Choose
a_j=j for j=1,…,r, or a_j=j+1 for
the opposite output sign. Form

    (l_j,h_j,d_j) = (2a_j b, b²−a_j², b²+a_j²),

dividing all three by two whenever
a_j is odd. These are positive
integer right triangles. All d_j
are odd, and l_j is odd exactly when
a_j is odd. The low ratios l_j/d_j
are increasing because a_j/b grows
and stays below 1/4. Each low ratio
is smaller than its high companion.

Take D the product of the d_j. Use
as m the low ratios multiplied by D
in order, then the high ratios times
D in reverse order. The resulting
integers increase strictly. Every
pair sums in squares to C=D². The
high and low legs have opposite
parity, and the odd common multiples
preserve alternation. This gives both
signs. The construction is deliberately
simple. T=πD/2 can grow rapidly.

### Turning indices into couplings

For **any** such list, use the
decreasing nodes

    x_j = 2−4m_j²/C,   P(x)=∏(x−x_j).

These are the desired eigenvalues
of J=2K. Put positive weights w_j
proportional to 1/|P′(x_j)|, summing
to one. Use the inner product
Σ w_j f(x_j)g(x_j) on polynomials
through degree n−1. The monic
orthogonal polynomials satisfy

    p₀=1,   p₁=x,
    p_{i+1}=x p_i−β_i p_{i−1},
    β_i=‖p_i‖²/‖p_{i−1}‖²,    i=1,…,n−1.

Indeed multiplication by x is
symmetric, so x p_i is orthogonal
to degrees below i−1. The coefficient
of p_i vanishes by symmetry of the
nodes and weights about zero. Taking
the inner product with p_{i−1} gives
β_i. At the last step p_n=P vanishes
on the nodes. In the orthonormal
basis multiplication by x therefore
has zero diagonal and adjacent
entries √β_i. Use k_i=√β_i/2.

To see why this matrix reflects,
interpolate the values (−1)ʲ⁻¹ on
the nodes. They have norm one and
are orthogonal to all degrees through
n−2 because

    Σ f(x_j)/P′(x_j) = 0    for degree f≤n−2.

This is the leading coefficient of
the Lagrange interpolation formula.
The interpolating polynomial for the
signs itself has positive leading
coefficient. Hence its values form
the last orthonormal polynomial.
The normalized eigenvectors of J
have entries √w_j times the successive
orthonormal polynomials at x_j.
In particular their first and last
entries have equal squares. Reversing
the chain leaves the spectral weights
at the first site unchanged. These
weights and nodes uniquely determine
the matrix by the recurrence above
(apply the polynomials to site one,
recovering successive unit vectors
since the adjacent entries are
positive). So RJR=J. The endpoint
signs give exactly the required parity.
All eigenvalues of H are positive,
since m_j>0. This also proves positive
definiteness of the nonlinear potential
as a quadratic form in U.

## Shortest times

For even n all paired integers have
opposite parity, so C is odd. Search
all 0<a<b with a²+b²=C. Sort by a.
Select r pairs with alternating a
parities. A longest subsequence is
obtained by taking the first a from
each consecutive parity run. At most
one can be taken per run. Its first
r entries give the lexicographically
first answer if there are enough.

The [driver](mirror.py) generates
pairs through C=250000. The
[checker](check.py) scans odd C with
integer squares and tries subsequences.
Every length tested found a solution,
so the first C at each length is a
global minimum for **either sign
allowed**. The general lower bound
is C≥1+n² since mₙ≥n.

| Sites | Least C | Sign of selected mirror |
| ---: | ---: | ---: |
| 2 | 5 | − |
| 4 | 65 | − |
| 6 | 425 | − |
| 8 | 1105 | + |
| 10 | 12325 | + |
| 12 | 14365 | − |
| 14 | 32045 | + |
| 16 | 71825 | − |
| 18 | 204425 | − |

For example four sites use (1,4,7,8),
T=π√65/2 and couplings
(√2079/65, 6/13, √2079/65).
The [90 rows](tests.csv) give all
selected integers and exact coupling
squares as fractions. The checker
reconstructs the last orthogonal
polynomial by interpolation and then
recovers all coefficients by backwards
polynomial division. Both methods
agree exactly. At 18 sites even the
first coupling square has a denominator
above 10⁵⁰. This measures the size of
the exact description. Physical
tolerance requires a separate analysis.

## Why the exact nonlinear mirror fails

For any fixed T the homogeneous
nonlinear time-T map is real analytic
in the initial fields and velocities.
Energy positivity bounds both on
every real solution. Locally the
polynomial force extends to complex
arguments. On a bounded complex ball
the time integral map for the first
order system is a contraction over
a sufficiently small interval, for
initial states in a smaller ball.
The Picard iterates are holomorphic
in the initial data and converge
uniformly there, so the same holds
for the local flow. Cover a finite
real orbit by finitely many such
steps, shrinking the neighborhood
of the launch as needed. This proves
real analyticity near every real
launch.

Consequently if at a fixed time the
signed mirror relation for displacements
held on an open set, the identity
theorem would extend it to every
launch. Take y₁=1 and all other sites
exactly zero, all at rest. The last
site stays zero because its force has
a factor yₙ. Either sign of the target
would require its final field to be
one. This contradiction applies even
if the alleged open set consists only
of tiny displacements. The same proof
works on the displacement subspace
with all initial velocities fixed at
zero. It leaves open special launches
and state-dependent arrival times.

### Stress tests

The [controls](controls.csv) start
only the first site at displacement A,
all velocities zero. Use A=amp6·10⁻⁶.
Write y=1+A z and evolve z so that
the scaled deficit is −2z−Az².
At A=0 this gives the linear limit
with unit scaled input. A separate
linear trial reduces every coupling
by 100 parts per million. This
preserves the eigenvectors but shifts
each squared frequency toward two.
At the original mirror time the
phase change on mode j becomes

    T [√(λ_j+10⁻⁴(2−λ_j))−√λ_j].

Long times and soft modes can make
even small coupling errors important.

The table shows the largest absolute
component error over scaled positions
and velocities at T, approximately.
Raw errors for A>0 multiply by A.

| Sites | Linear | Linear detuned | A=10⁻⁵ | A=.01 |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 10⁻¹⁰ | .000211 | .0000160 | .0162 |
| 4 | 5·10⁻¹⁰ | .000889 | .0000984 | .0996 |
| 6 | 10⁻⁹ | .00185 | .0000265 | .0269 |
| 8 | 1.9·10⁻⁹ | .00332 | .00000662 | .0229 |

All [predictions](PLAN.md) passed.
The last four columns in the CSV
are scaled by 10¹⁰. The driver uses
RK4 with step ≤1/256. The checker
expands the cubic force separately
and extrapolates symmetric mechanical
steps of length ≤1/32 with one through
four subdivisions. Relative energy
drift rounded to zero in the driver
and stayed below 4.89·10⁻¹⁴ in the
checker. The largest discrepancy in
any reported reading was below
1.92·10⁻⁹. These are numerical
challenges at specific launches.

The exact linear operation uses
purpose-built couplings and one
chosen readout time. It transmits a
state without copying it, and has no
directed or irreversible stage. There
is no claim of simultaneous transfer
of arbitrary **spatial** Fourier modes
around the ring.

    python run.py 602
    python -B experiments/602-mirror/check.py --details
