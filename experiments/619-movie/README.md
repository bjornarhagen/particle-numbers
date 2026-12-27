# 619 · What a single receiver movie can identify

**One fixed receiver can determine
all local angles and magnitudes for
arbitrary smooth carriers.** The
construction uses a smooth profile
with structure at arbitrarily fine
scales. Another fixed, nonconstant
profile can miss even the direction
of travel forever.

Here a movie consists of exact
intensity values at all positions
throughout one open time interval
from launch. There are no repeated
trials. The equations, ring length
96 and smooth initial data are as
in [599](../599-fronts/).

    I=|v|²,    U=C²,     □=∂tt−∂xx,
    □C=(1−U−2I) C,     C(x,0)=G(x)>0,  C_t(x,0)=0,
    □v=f v,             f=1−2U−16I.

View v as a vector in a real plane.
The initial v and v_t are unknown.
Only U is observed. A single global
rotation or reflection of the plane
is always invisible.

## A receiver that determines the local data

**Theorem.** Choose smooth periodic
G>1 that is real analytic on no
open arc. Equal movies, however
short, imply equal pointwise Gram
matrices of (v,v_x,v_t) at launch.
These matrices contain all six dot
products, even at zeros of v.

The receiver can be specified
explicitly. Put κ=2π/96 and take

    G(x)=2+Σ[n≥1] 2^(−n²) cos(2ⁿ κx).

It stays above one and every
differentiated series converges
uniformly. At x/96 dyadic, all but
finitely many cosines are one.
For the derivative of order 2j,
after removing the common sign and
factor κ²ʲ, term n=j alone is
2^(j²). The finite exceptions cost
at most exponential growth in j.
This violates any analytic bound
A B²ʲ (2j)! at that point. Such
points are dense.

### The only two missing energies

By compactness, for a short initial
time C>1 everywhere. Thus U gives C
and 2I=1−U−□C/C. Two candidates
v and w have identical I and f<0.
In null coordinates u=t+x, l=t−x
we have 4v_ul=f v and similarly for
w. Consequently

    A=|v_u|²−|w_u|² depends only on u,
    B=|v_l|²−|w_l|² depends only on l.

Indeed ∂l|v_u|²=f I_u/4 and likewise
for the other terms. The movie
already determines

    v·v_u=I_u/2,    v·v_l=I_l/2,
    v_u·v_l=I_ul/2−f I/4.

It suffices to rule out a nonzero
A or B. We work on small unwrapped
arcs throughout.

Suppose A≠0 at some launch point.
It stays nonzero on an arc where
we can further arrange I>0. Indeed
if v=w=0 identically along the
initial arc, v_x=w_x=0 and I_tt
determines both squared speeds, so
A vanishes there.

Locally write v=√I exp(iθ),
w=√I exp(iψ). We cannot have B
identically zero on the arc just
chosen. Otherwise B=0 on an open
strip by dependence on l alone.
Then θ_l²=ψ_l² and θ_u θ_l=ψ_u ψ_l
imply θ_l=ψ_l=0 there since A≠0.
One phase has nonzero u derivative
on a smaller set. The imaginary
part of its wave equation forces
I_l=0 there. The corresponding
carrier has zero mixed derivative
despite f<0 and I>0, impossible.
Starting with B≠0 works the same
way with u and l exchanged.

We may therefore take an initial
arc where both differences are
nonzero. They have opposite signs,
since θ_u θ_l=ψ_u ψ_l. Interchange
the candidates if needed for A>0.
All strict inequalities persist in
a small adjoining open region.

### Four functions of one variable

Change coordinates by
ξ_u=√A=a(ξ)>0 and η_l=√(−B)=b(η)>0.
Now

    I(θ_ξ²−ψ_ξ²)=I(ψ_η²−θ_η²)=1,
    θ_ξ θ_η=ψ_ξ ψ_η.

Squaring the last equality gives
θ_η²=ψ_ξ², hence θ_ξ²=ψ_η².
The latter derivatives never vanish.
After possibly replacing ψ by −ψ,
we have θ_ξ=ψ_η and θ_η=ψ_ξ.
Add and subtract to obtain

    R=ξ+η,    S=ξ−η,
    θ=α(R)+β(S),    ψ=α(R)−β(S),
    4I α′β′=1.

Set X=1/√(2|α′|), Y=1/√(2|β′|).
Thus I=X²Y². The real part of the
v equation now gives

    H=X″/X−1/(4X⁴),    K=Y″/Y−1/(4Y⁴),
    f=4ab(H−K).

Indeed □=4ab(∂RR−∂SS). All quantities
are determined locally by the four
smooth functions a(ξ), b(η), X(R),
Y(S) and constant phase choices.

### Why a disagreement forces analytic patches

We will show that in every open
subset of this region some smaller
open patch has real analytic fields.
Put Q=f/C. First suppose we can
restrict to Q_ξ Q_η≠0. Use

    C = √[1/2−8X²Y²−2ab(H−K)],
    4ab C_ξη−(1−C²−2I) C = 0.

After substitution into the second
line, the highest derivatives of
the four functions and the partial
derivatives of the equation with
respect to them are

| Variable | Highest derivative | Multiplier |
| --- | --- | --- |
| a | a′ | −b Q_η |
| b | b′ | −a Q_ξ |
| X | X⁽⁴⁾ | −4(ab)²/(X C) |
| Y | Y⁽⁴⁾ | −4(ab)²/(Y C) |

For example ∂C/∂a=−Q/(4a).
Differentiate this in η to find
the multiplier in 4ab C_ξη. The
opposite signs of ∂η R and ∂η S
give the same sign in the last
two rows.

Take all four third partial derivatives
of the equation in ξ and η. The
new highest derivatives have orders
4,4,7,7. They enter linearly with
columns given by the multipliers
above times

    (r³, r²s, rs², s³)ᵀ

for directions (r,s) equal respectively
to (1,0),(0,1),(1,1),(1,−1).
This follows from the chain rule
because only putting all three
derivatives on one highest term
can produce that order. Those four
columns before scaling have nonzero
determinant of magnitude two.
Thus the highest derivatives are
analytic functions of lower ones.

This gives analyticity of all four
functions locally. Collect all
derivatives below the newly solved
orders as a vector. Its derivatives
in ξ and η are analytic functions
of that vector. Restrict to a line
of direction (1,2), along which
all four arguments vary, to obtain
an analytic ordinary differential
equation. Its solutions are real
analytic by [complex Picard iteration](https://www.ma.huji.ac.il/~razk/Teaching/LectureNotes/LectureNotesAsymptotics.pdf#page=27).
Recover the phases by integration
and the original coordinates by
the analytic equations for ξ_u,η_l.

### If a multiplier vanishes

If there is no point of an open
set with Q_ξ Q_η≠0, restrict to a
smaller set where Q depends on only
one coordinate. Indeed if one
derivative is nonzero anywhere,
the other vanishes in a neighborhood.
Interchange the coordinates if needed
to take Q=Q(ξ), allowing a constant.
The formulas for C,I,H,K retain their
form under the interchange with
S replaced by −S.

Let D=4C+Q. The equation for C gives
C_ξη<0, so C_η cannot vanish on an
open set. Restrict to C_η≠0 and
then D≠0, possible since D_η=4C_η.
Use

    2C²+QC+16I−1=0

to regard C as analytic in Q,I.
Thus C_I=−16/D, C_IQ=16Q/D³
and I_η=−D C_η/16≠0.

Eliminate ab from the receiver
equation via 4ab(H−K)=QC. This gives

    Q C_ξη − (H−K)(1−C²−2I) = 0.

The highest derivatives are now
Q′, X″, Y″. The first multiplier is
Q C_IQ I_η, nonzero since Q<0.
The other two are L/X and −L/Y,
where

    L = 2Q C_I I − (1−C²−2I).

Indeed I_ξη has top terms
2I(X″/X−Y″/Y). We can restrict
further to L≠0. At fixed ξ,

    D L = −32 Q I − (4C+Q)(1−C²−2I)

is a polynomial in C with leading
term 3C³ after eliminating I. It
cannot vanish on an open interval
of varying C. The three second
derivatives of the equation now
give the same argument with columns
(r²,rs,s²)ᵀ in directions (1,0),
(1,1),(1,−1), again with determinant
of magnitude two before scaling.
This gives analytic Q,X,Y. Also
ab=QC/[4(H−K)] is analytic. Fixing
one variable and then the other
shows that both positive factors
are analytic separately.

### Passing back to the initial arc

The analytic patches obtained above
need not reach launch. We explain
why even this weaker conclusion
contradicts the choice of G.

Write Z=(C,Re v,Im v). In the
original null coordinates

    Z_ul = F(Z)

for a polynomial F, including the
factor 1/4. Analyticity in u at one
fixed l₀ propagates in u along any
compact interval of l through l₀
inside a solution rectangle. Indeed

    ∂u Z(u,l) = ∂u Z(u,l₀) + ∫[l₀,l] F(Z(u,s)) ds.

Treat this as an ordinary equation
in u for continuous functions of l.
On a small complex disc around
u₀ extend the first term analytically
and integrate in u starting at the
real slice Z(u₀,·). On a bounded
ball in the supremum norm the
polynomial is Lipschitz after
complexifying its real components.
The iteration contracts for small
disc radius, since the Lipschitz
cost is multiplied by the radius
and the l interval length. Boundedness
keeps it in the ball for sufficiently
small radius. Uniform convergence
preserves analyticity in u, and
uniqueness gives the actual solution
on the real slice. The reverse
argument propagates analyticity in l.

Choose a short initial interval J
so that u∈J, l∈−J fits inside a
smooth solution rectangle. Smooth
solutions extend a little backwards
by time reversal and local existence
as in [569](../569-certificate/README.md#the-continuous-model).
The half with u+l>0 can be taken
inside our disagreement region.
There the union of analytic patches
is open and dense by the reductions
above. Its projections onto u and
onto −l are both open dense subsets
of J. Pick x₀ in their intersection.

There is an analytic u trace near
u=x₀ at some fixed l, and an analytic
l trace near l=−x₀ at some fixed u.
Propagate them to the two crossing
null lines through (x₀,−x₀). Joint
analyticity follows by integrating
Z_ul=F(Z) on a small complex bidisc.
Use the sum of the two given traces
minus their common center value as
the initial term and add the double
integral of F. The same contraction
argument now uses the product of
the two radii. Therefore G(x)=C(x,−x)
in null coordinates is analytic
near x₀. This contradiction rules
out nonzero A or B and proves the
local theorem.

### Extension after the plan

**Strict positivity of G suffices
in place of G>1**, still requiring
no open arc of analyticity. It
gives C>0 initially. Here are the
extra cases needed when f can vanish
and C_ξη may change sign.

1. In the one-sided case A≠0,
   B=0 the argument gives I_l=0
   and f=0 on an open patch. But
   f=0 gives I=(1−2C²)/16 and
   C²≤1/2. Thus C_l=0 while
   □C=(7/8−3C²/4)C>0, impossible.
2. For the four-function reduction
   it suffices in any open set to
   find a smaller analytic patch.
   Either we can restrict to f≠0,
   or f vanishes throughout. In
   the latter case H(R)=K(S), so
   both are constant on a smaller
   rectangle in R,S. Their defining
   ordinary equations make X and Y
   analytic. Thus C=√[(1−16I)/2]
   is analytic in ξ,η. The strictly
   positive receiver force above
   determines ab by division by
   4C_ξη, so the rates are analytic.
3. For f≠0 the only extra issue is
   the reduced case Q=Q(ξ) when
   C_η vanishes throughout an open
   patch. Then I_η=0 too, so
   X′(R)/X(R)=Y′(S)/Y(S) is locally
   constant. Thus X,Y are analytic.
   Now C_ξη=0 implies C²=1−2I,
   also analytic. Use ab=f/[4(H−K)]
   as before. Where C_η≠0 the
   original reduction applies since
   it only needs Q≠0.

These steps retain density of the
analytic patches in the assumed
disagreement region. The launch
contradiction is unchanged.

### What becomes global?

If the Gram matrix has rank two
everywhere, the local theorem gives
one global orthogonal map O. At
each point two independent columns
determine O uniquely and smoothly
on a neighborhood by matrix inversion.
These maps agree where they overlap.
From w=Ov and w_x=Ov_x we have
O′v=0. Where v≠0 the skew matrix
Oᵀ O′ must vanish since a nonzero
skew matrix in dimension two is
invertible. Such points are dense,
as an arc of zeros would have rank
at most one. Continuity gives O′=0
everywhere.

For arbitrary smooth data, before
time 24 **no fixed G can guarantee
one global O**. Take two narrow
nonzero smooth bumps at antipodes
with the same carrier direction,
zero velocities, and reverse one
bump alone. For any chosen horizon
below 24 make the bumps narrow
enough that each past cone sees at
most one. A separate rotation on
each cone gives identical movies
by [finite propagation](../588-identity/).
No one rotation or reflection maps
both. The pointwise Gram matrices
agree perfectly. Whether a sufficiently
long movie with the above G fixes
all relative orientations remains
open here. The repeated launches
in 599 do resolve them by time 24.

## A patterned receiver that can miss a distinction forever

The positive theorem uses a specific
regularity contrast. We now construct
**nonconstant positive analytic** G
giving exactly identical movies at
all times for two carriers whose
local Gram matrices differ.

Use a positive spatial amplitude
A(x), a phase θ and ω>0. Take

    C(x,t)=G(x),
    v±(x,t)=A(x) exp(iθ(x) ± iωt).

For a positive integer winding h set

    j = hκ / mean(A⁻²),     θ′=j/A².

Then the phase gains 2πh around
the ring and the imaginary part of
the carrier equation holds. The two
remaining equations are

    −G″+(G²+2A²−1)G=0,
    −A″+(2G²+16A²−1−ω²)A+j²/A³=0.

The constant branch has parameter
s∈(0,1/2) and values

    A=r=√s,   G=g=√(1−2s),
    ω²=h²κ²+1+12s.

We use [bifurcation from a simple
eigenvalue, Crandall and Rabinowitz](https://www.sciencedirect.com/science/article/pii/0022123671900152).
Here are the spaces, the linear
test and the local reduction.

Restrict to real even periodic
functions. Write G=g+u, A=r+w with
mean(w)=0, and add a free scalar d
to the displayed ω². For u,w use
the Banach space of Fourier series
with finite sum of (1+n²) times
the absolute mode coefficients.
For both equations use the space
with the unweighted sum. Second
derivatives act boundedly between
these spaces and the inputs are C².
Products are bounded in the input
space by convolution, since

    1+(m+n)² ≤ 2(1+m²)(1+n²).

Around positive constants reciprocals
are analytic by the geometric series.
Thus the two left sides define an
analytic map of (s,u,w,d), vanishing
on (s,0,0,0).

Linearize there in (u,w,d). The
variation of j is zero since
mean(w)=0. On constant modes the
map from (mean(u),d) has rows
(2g²,0),(4gr,−r), hence is invertible.
On cosine n≥1 with λ=n²κ² the
matrix is

    [ λ+2g²       4gr             ]
    [ 4gr         λ+32s−4h²κ²     ].

Eliminating u gives the scalar

    L(s,λ) = λ+32s−4h²κ²
             −16s(1−2s)/(λ+2−4s).

For fixed λ the subtracted term
equals 8s times a decreasing factor
between zero and one. Hence L_s≥24.
Also L increases strictly with λ.
There is a simple zero in (0,1/2)
exactly for 0<4h²κ²−λ<16. The
choice h=n=1 works.

At the root there is exactly one
kernel vector up to scale. Its
(u,w) components are the chosen
cosine times

    e = (−4gr/(λ+2g²), 1)

and d=0. No other mode is singular.
The range has codimension one,
missing the same direction in that
cosine, since the matrix is symmetric.
The inverse on complements is bounded.
There are only finitely many low
modes and the high mode inverses
are O(n⁻²), giving exactly the
required Fourier weight. Pairing
the parameter derivative of the
matrix on e with e gives L_s≠0.
Indeed eliminating the first
component gives eᵀ matrix e=L,
and differentiating e contributes
zero at the root.

For clarity, split the input as
amplitude t times this kernel vector
plus an unknown in its complement,
using t here only as a branch
parameter. Project the equation
onto its range. By the implicit
function theorem the complementary
unknown is analytic in (s,t), zero
at t=0 and with zero t derivative
at the root. The remaining scalar
equation paired with e vanishes
at t=0 for every s. Divide by t,
extending analytically. Its s
derivative at the root is the
nonzero pairing above, since any
extra term through the original
linearization lies in its range.
The scalar implicit function
theorem now gives s(t).

Both cosine coefficients are nonzero
to first order. Thus for sufficiently
small nonzero t, both G and A are
nonconstant. They remain positive,
ω² stays positive, and the stationary
ordinary equations imply real
analyticity in space. This proves
existence of actual patterned
receivers. We do not prescribe
one independently in advance of
this construction.

### Another receiver sees the difference

The two signs give identical U=G²
forever. Yet v_x·v_t=±ωj, excluding
a common orthogonal map. To show
this difference is observable in
the same class of instruments,
consider separately a receiver
launched at one at rest. Keep the
carrier launches fixed.

Use [the identities in 612](../612-edge/)
with J=v_x·v_t. At launch I_t=0
and W=D_t−f I_t is independent of
receiver choice, hence zero from
the stationary movie. J is constant
in space. Thus M=I_xxt+4W−8J_x=0.
The change in f_x from the stationary
profile is 4GG′. Since f_t=0 for
both launches, R_t changes from zero
by 8J·4GG′. All odd derivatives
of I through order three still
vanish by D_t=0, and the corresponding
odd U derivatives through five vanish
by the receiver equation. Hence
R_t=I₅/2, using numeric subscripts
for ordinary time derivatives at
launch. It follows that

    U₇(+)−U₇(−) = −512 ω j G G′.

Indeed U₇=−4I₅ for this receiver.
The displayed difference is nonzero
somewhere. The two indistinguishable
movies in the constructed instrument
do conceal a physically different
response in a different preparation
of the model.

## A limit on noise tolerance

Fix one of the two-sign examples
above, including its nonconstant
profile G. Perturb that profile
to G+δG₀ with δ>0 and G₀ the
nowhere analytic example in the
first section. Leave **both carrier
launches unchanged**. The perturbed
profile remains positive and is
analytic on no arc, since subtraction
of the analytic G would contradict
the choice of G₀. By the extension
it distinguishes this pair on every
positive observation interval from
launch. Their local difference
2ωj in the dot product is fixed.

Yet on every fixed finite time
interval the two movies approach
one another in each fixed finite
Cᵏ norm as δ tends to zero. To
see this, compare each perturbed
solution to its own smooth stationary
background for C and rotating
background for v. Initial data
changes in any fixed number of
spatial derivatives are O(δ).
Apply the one-dimensional wave
integral to differences and their
spatial derivatives. Up to an exit
of the spatial derivatives through
the chosen order from a unit
neighborhood of the reference,
the polynomial sources in those
derivatives are uniformly Lipschitz.
The initial displacement contributes
O(δ), speeds are unchanged, and
the integral contributes at most
a constant times the integral of
the supremum difference so far.
Grönwall gives O(δ), preventing
exit for small δ. Differentiating
the wave integral once in time
uses endpoint values and one
additional spatial derivative of
the initial displacement. Further
time derivatives follow by the
equations using enough spatial
orders. Squaring the receiver
preserves this convergence. The
two unperturbed movies coincide.

Thus no positive separation margin
for this pair holds uniformly over
the successful profiles just built.
This does not show discontinuity
for one fixed profile. Nor does
the local theorem supply a stable
decoder. The infinite series has
finite energy but its exact fine
structure and an exact continuous
record were supplied. A finite
Fourier truncation is analytic.

## Algebraic checks

All [predictions](PLAN.md) passed.
The [tests](tests.csv) give 102
interior mode crossings. At h=n=1
the critical s lies between
.000535078699 and .000535078700.
In 18 cases the right endpoint
was still negative, in 12 the
left endpoint was nonnegative.
The [driver](movie.py) bisects L
using rational intervals. The
[checker](check.py) evaluates
the full two-by-two determinant
at bracket endpoints. For π they
use 16 atan(1/5)−4 atan(1/239)
and 4[atan(1/2)+atan(1/3)]
respectively, by tangent addition
and alternating series bounds.

The [controls](controls.csv) tested
the highest derivative matrices.
The four-direction matrix had rank
four in 36 cases and rank three
in all 18 with Q_η=0. The reduced
matrix had rank three throughout.
The driver uses elimination. The
checker differentiates the implicit
expressions for C², varies the
highest derivatives by one and
checks the resulting multipliers
and the independent direction
determinants. The tested coefficients
are local algebraic probes. Existence
of the stationary branch and the
movie identification claims rely on
the proofs above.

    python run.py 619
    python -B experiments/619-movie/check.py --details
