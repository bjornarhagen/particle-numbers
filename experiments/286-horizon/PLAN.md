# 286 · Can waiting and guessing drive the error to zero?

Take the ring, known twist, identical copies and two exact
labelled site images of [282](../282-twoframes/). Consider only
**nonresonant** twists, c=n/2−nφ/π nonintegral. Fix n≥3.
Start at time zero. A measurable strategy sees the first image
and chooses a second time t, possibly using an independent random
seed. It must report |W| of the initial polygon or be scored wrong.
Allow any fixed bounded window 0≤t≤T.

Draw one unit ray in ℂⁿ from Haar probability. Let g be the least
distance of the initial polygon to zero, including edge interiors,
and let a be the initial unitary Fourier amplitudes. Predict
constants η,p>0, independent of strategy, with

    Pr(error and g≥η and min_k |a_k|≥η) ≥ p.                        (1)

Thus **neither randomizing nor adapting the time can remove
the risk**, even well inside the class in [280](../280-snapshots/).
All parameters of the ring and T may enter the constants.
For n=3,4,5,6 we predict (1) even for **all t≥0 without a
horizon**. No horizon-independent lower bound is claimed here
for n≥7.

A strategy given exact probabilities and randomness can simulate
independent shots at these two times. The bound applies also to
that weaker model. Three adaptive snapshots at fixed nonresonant
twist can instead attain any positive target error uniformly on
the indicated class. Indeed [280](../280-snapshots/) gives
uniform ray accuracy for a positive amplitude threshold, winding
is locally constant at g>0, and closed gap classes of different
winding have a positive ray separation by compactness. One can use
the finite-sample argument of [283](../283-risk/) with a union
bound on 3n probabilities.

## How to certify positive average risk

The quantifier in [282](../282-twoframes/) only gave one pair
for each time. That alone has no implication for the average.
We use the branch argument in [283](../283-risk/). Here the
first list P is the vector of site probabilities. Given P in the
simplex interior the n−1 relative phases are independent uniform
angles. The prior density of P in n−1 free coordinates is (n−1)!.
This follows by normalizing n independent circular Gaussians and
changing from their exponential squared lengths to total and
proportions.

Call a point regular for the second readings if their derivative
in the n−1 relative phases is invertible after removing the
fixed total. This condition is separate from polygon regularity.
We can use affine changes of readings computable from P and
the chosen propagator, invertible at ordinary parameter values.
At a singular parameter we may even use hypothetical extra
coordinates provided the actual readings can be obtained from
them. We require smooth charts for the changed readings in P,
phases and the parameters locally.

Our task is to cover the allowed parameters by finitely many
charts. In each it suffices to find two states at **uniform P**
with identical changed readings, regular for them, positive g
and different |W|. Here are the details.

1. By local inversion on disjoint phase neighborhoods we get
   two smooth inverse branches on a common open box of readings.
   We may restrict to a subbox where every Fourier amplitude
   on both branches is nonzero. For positive P each amplitude is
   a nonzero trigonometric polynomial in the relative phases.
   Its nonvanishing set is dense and open, and this property
   transfers to each local image.
2. Keep the two branches on a fixed smaller closed box with
   positive volume, uniformly for P and parameters near the
   specified values. Shrink the neighborhoods so g and every
   Fourier magnitude are bounded below by some η>0. Winding
   remains constant on each branch. Bound the absolute forward
   phase determinants above by some M>0 throughout.
3. At each common reading at least one label is wrong. Thus
   the Haar phase mass of mistakes meeting the restrictions is
   at least the box volume divided by (2π)^{n−1} M by change
   of variables. This holds at each fixed P and time in the
   neighborhoods. The decision is the same on both branches
   even if the hypothetical extra readings are ignored.
4. For a finite cover take the minimum of these positive bounds
   and of the η values. Intersect all the P neighborhoods at
   the same uniform P. Integrating on this intersection gives
   (1), regardless of the time selected for each P. No continuous
   dependence of the strategy on P is assumed. Integrating also
   over the independent seed handles randomized protocols.

## A test using only pure modes

Use θ=2π/n, b_k=cos(θk+φ) and Fourier multipliers z_k=exp(2it b_k).
Drop a common phase. At the pure mode k and uniform P the second
image is uniform. On phase harmonic h≠0 its spatial transform
has derivative multiplier

    i [z_{k+h} conj z_k − z_k conj z_{k−h}].                         (2)

This [derivative](../282-twoframes/PLAN.md#the-derivative-and-its-blind-frequencies)
vanishes exactly at z_{k+h} z_{k−h}=z_k². A usable mode has
|k|<n/2 in signed representatives, hence gives regular winding k.

Suppose just **one** usable mode has invertible derivative.
Then the phase determinant at uniform P is nonzero densely by
trigonometric polynomial uniqueness. Take another usable mode of
different winding magnitude. Near it choose a point regular for
the readings so close that its readings are also realized near
the invertible mode by local inversion. This gives the two
branches. The argument also works for our smooth extensions of
the readings at singular parameters, for which phase dependence
stays trigonometric and all pure modes still agree.

### A finite horizon at n≥5 except six

At t≠0 a singular mode k must have

    (4t/π) b_k sin²(πh/n) ∈ ℤ

for some h=1,…,n−1. Each b_k is nonzero by nonresonance.
The positive and negative b_k form two consecutive cyclic blocks.
One has at least ⌈n/2⌉ entries. In particular at five sites the
blocks have lengths two and three, since an open semicircle
cannot hold four of the equally spaced points. Take three
consecutive entries in the longer block, centered at k.

If all three modes were singular then both b_{k±1}/b_k would
be **positive rational multiples of ratios of squared sines**
from this grid. But their sum is X=2cos θ. Write ζ=exp(iθ).
The squared sines are (2−ζ^h−ζ^{−h})/4. Under any cyclotomic
substitution ζ↦ζ^r with gcd(r,n)=1 these stay positive.
Such substitutions preserve rational identities by irreducibility
of the cyclotomic polynomial. One of them sends X to a negative
value. Take

    odd n           r=(n−1)/2,
    4 divides n     r=n/2−1,
    n=2 mod 4       r=n/2−2   for n≥10.

In each case n/4<r≤n/2 and gcd(r,n)=1. The third rule fails
at six, where X=1. This contradiction leaves an invertible
derivative. If necessary at even n, replace k by its opposite,
which has the same singular harmonics since b changes sign.

Near t=0 subtract P from the second list and divide by t.
These coordinates extend smoothly, and at zero all modes give
the same zero vector. Formula (2) divided by t has limit
8 sin²(πh/n) b_k, nonzero at every h≠0. Thus compactness of
[0,T] gives the required cover.

For clarity, the needed cyclotomic fact follows from this
standard argument. For any prime p not dividing n, let f be
the monic minimal polynomial of ζ, and g that of ζ^p. Both
divide xⁿ−1 in ℤ[x] by the monic Gauss lemma. If different
their product divides it. But f divides g(x^p), which reduces
modulo p to g(x)^p. Thus their reductions would share a
nonconstant factor even though xⁿ−1 has no repeated roots
modulo p. This proves f=g. Apply successively to the prime
factors of r.

## Trying to break the proof at late times

The time axis is not compact. Taking limits of the multipliers
can introduce points with **all** pure-mode derivatives singular.

For example take n=5 at zero twist. Relative to mode zero the
phases on modes 1 and 2 have angular speeds
2(cos θ−1), 2(cos(2θ)−1). Their ratio in the latter-to-former
order is 2+X, irrational. We can set the first relative multiplier
to −1 and approach −1 also on the second along arbitrarily late
times by density of irrational rotations. This density follows
by the pigeonhole principle, which supplies a positive multiple
with arbitrarily small nonzero distance to an integer. Iterating
that step from any starting point approximates the whole circle.
Both opposite-frequency partners have the same multipliers.
At the limit (1,−1,−1,−1,−1) every mode is singular by (2).

This is a failure of the derivative test. To test whether a late
time can actually drive error to zero, examine the whole compact
multiplier family at n=3,4,5,6. We will cover all these limits,
including the one above, by using extra coordinates at some
points and explicit mixed states at others.

### How to pass an exceptional point

For three and five sites allow every unit-modulus vector z,
up to common phase. At four and six use, respectively,

    (a,b,conj a,conj b),
    (a,b,b/a,conj a,conj b,a/b),                |a|=|b|=1.

These families contain the actual propagators by the cosine
addition formula. There are only finitely many centers z★
to be resolved with a directional limit.

Near each such point put z_j=z★_j exp(iε v_j) with v a real
unit vector in the local phase space, ε≥0. At odd n take v
of mean zero. At n=4,6 it has the respective form

    (A,B,−A,−B),    (A,B,B−A,−A,−B,A−B).

Use all possible directions. If harmonic h of the second
intensities is known from P at z★, subtract that known value
and divide by ε, with its smooth extension at ε=0. Keep all
other harmonics unchanged and retain only the independent
real coordinates. At positive ε this is invertible, and at
zero it can only supply extra information. The scaled
derivative at a pure mode k on harmonic h then has magnitude

    |v_{k+h}+v_{k−h}−2v_k|,

by (2). At n=4,6 this is 4 sin²(πh/n) |v_k|. If the extended
readings give the two branches in each direction then a finite
cover of the direction sphere works on a full neighborhood,
including the point itself. The complement of these finitely
many neighborhoods in the compact parameter space remains compact.

### Three sites

If all three pure modes are singular then successive ratios
z_{j+1}/z_j are constant by (2). This is a cyclic shift of the
sites up to phase. Scale all harmonics since the shifted list
is known. At least one v_k is nonzero, and its second difference
equals −3v_k. This gives a usable mode.

### Five sites

Suppose all five modes are singular. Write ξ_j for their phases
modulo 2π. At each j at least one of h=1,2 works in

    ξ_{j+h}+ξ_{j−h}=2ξ_j.

Choose one such h per site. At least three choices agree.
Relabel indices temporarily by multiplication by 2 if necessary
to make this majority h=1. It suffices to consider the following.

* If at least four use h=1, the cyclic differences are all equal.
* For three using h=1 and the remaining two adjacent, take
  h=2 at 0,1 and subtract ξ₁ from all. Then the phases in order
  1,2,3,4,0 are 0,d,2d,3d,4d. The equation at 0 gives 5d=0,
  so again the differences are constant.
* For h=2 at 0,2 put ξ₂=0. The phases at 2,3,4,0 are 0,d,2d,3d
  and 2ξ₁=3d. The equation at 0 gives 5d=0. Thus ξ₁ equals
  −d or −d+π.

Undoing the relabeling, z is a shift times phase, with possibly
one mode flipped in sign. For a shift, scale all harmonics.
The same classification over **real** v instead of phase classes
forces a constant vector if every mode fails in the extension.
This would contradict mean zero and unit norm.

For a shift with one sign flip ignore the shift and overall
phase. First flip mode 0. The site map is subtraction of twice
the mean. Omit common normalization and put Z=exp(2πi/3).
Use these waves of unit site magnitude,

    (1,Z,conj Z,Z,conj Z),    (1,Z,conj Z,conj Z,Z).

Each has sum S=−1 and identical second readings, since each
|x_j−2S/5|² sees only the real part at this S. Both derivatives
are invertible in relative phases. Indeed with phase velocities
u_j, a null variation implies

    (2S/5−Re x_j) Re S′ + Im x_j (S u_j−Im S′) = 0.

The first site forces Re S′=0. Then u_j=Im S′/S on all four
other sites, hence also at zero by summing Im x′_j. This is
only a common phase change.

To flip mode k=0,1,2 multiply the sites by exp(iθkj). This
conjugates the original map by a modulation which preserves
both intensities and phase derivative ranks. The initial
windings become, respectively,

    k=0    ( 1, 0),
    k=1    (−2,−1),
    k=2    (−1, 0).

Indeed the first wave has four increments 2π/3 and one
−2π/3. The second has two of each and one zero. At both
positive k the positive increments wrap after adding kθ
and no others do. Conjugate the whole pair for negative k.
All inequalities are strict. This resolves the attempted
late-time counterexample.

### Four sites

By [282](../282-twoframes/) failure of both modes 0 and 1
requires a,b fourth roots of unity. Both real gives a shift
so scale every harmonic. If both are imaginary, propagation
sends every parity to the other one. Scale harmonic 2 whose
value equals the negative of its known initial value at that
point. Harmonic 1 and its conjugate already have nonzero
derivatives at 0 and 1. In either case choose between 0 and 1
with v_k≠0.

When a is real and b is imaginary the site matrix, after an
output permutation and common phase, again subtracts twice
the mean. Use

    (A+B+C, A−B−C, −A+B−C, −A−B+C)

as site phases. Three contrasts of the output intensities, the
sum on sites 0,j minus the sum on the other two, j=1,2,3, are
proportional to

    sin(2B)sin(2C),    sin(2A)sin(2C),    sin(2A)sin(2B).

This follows by taking the differences of the squared two-site
sums. These coordinates have invertible derivative when all six
sines and cosines are nonzero, by the determinant for three
pairwise products. Take A=π/12, B=π/8 and C=π/24 or π/2−π/24.
The two answers agree and both derivatives are invertible.

For a imaginary and b real use the same waves multiplied by i^j,
as in 282. In either case verify different |W| by the product of
cosines of half the **raw** cyclic phase differences. Its sign
is (−1)^W since every correction by 2π changes one sign. At
four sites |W| is only zero or one on regular polygons. Four
times the product is

    (cos(2B)+cos(2C)) (cos(2A)+cos(2B))              unmodulated,
   −(sin(2B)+cos(2C)) (cos(2A)−sin(2B))              modulated.

Use the product-to-sum identity on opposite edges. In the second
case the last raw difference subtracts an extra 2π from the
common ramp increment. Both signs switch since
|cos(2C)|>cos(2A)>sin(2B)=cos(2B)>0.

### Six sites

At h=1,2,3 the failure conditions at mode k from (2) are
z_k=1, z_k³=1, z_k⁴=1 respectively. If no ordinary usable
mode succeeds then a,b,b/a must each be third or fourth roots.
They are all third roots or all fourth roots since the ratio
of a nontrivial third root and nontrivial fourth root has order
6 or 12.

The all-one case is a shift and scales all harmonics. If a,b
are real but not both 1, then z_{k+3}=z_k. Propagation preserves
the two site parities separately, so scale harmonic 3. Two of
modes 0,1,2 have z_k=−1. At either of them only harmonic 3
needs scaling. At least one has v_k≠0 because among A,B,B−A
at most one is zero. This also ensures success at the all-one
case.

#### Third roots with ab=1

Here exclude the all-one case. The multipliers alternate between
a and b. Propagation mixes sites only within opposite pairs
{j,j+3} and preserves each pair's total intensity. Scale
harmonics 2 and 4, precisely the two failures at every mode.
Again choose k among 0,1,2 with v_k≠0.

#### Third roots with ab≠1

Here no scaling is needed. Take u=1 or 2 with exp(2iθu)=ab.
Use unnormalized sites of unit magnitude. For j=0,1,2 put

    x_j=exp(iα_j+iβ_j),     x_{j+3}=exp(iα_j−iβ_j),
    s_j=exp(iα_j)cos β_j,   d_j=i exp(iα_j)sin β_j.

Extend s periodically with period three and d antiperiodically,
so x=s+d. The even and odd Fourier groups give the propagated
wave

    a s_{j+u} + b exp(iθu) d_{j−u}.

Indeed on successive even modes the multipliers have ratio ab,
and on odd modes its reciprocal. Take α_j=jσ with σ=±2π/3.
Choose the sign so

    δ=arg(a/b)−θu+2uσ

is not a multiple of π. This is possible since the two choices
differ by 8πu/3. As δ is a multiple of π/3, its cosine is also
nonzero. Take all β_j equal to β, first π/12 and then 5π/12.

At general phases the three half sums within opposite output
pairs are cos²β_{j+u}+sin²β_{j−u}. The differences divided by
four, correcting known signs from d's extension, are

    cos β_{j+u} sin β_{j−u}
       sin(arg(a/b)−θu+α_{j+u}−α_{j−u})

using indices modulo three here. Thus the readings agree. The
sums' derivative is a nonzero multiple of differences in the
β variables around a three-cycle, so it fixes two relative
velocities. In the remaining common β coordinate the differences
have derivative cos(2β) sin δ on all three. In the α coordinates
their derivative is cos β sin β cos δ times the differences
around a three-cycle, filling the complementary plane. This
gives full rank five. Four edge increments equal σ, the remaining
two are σ±2β before principal correction. At the first β neither
wraps. At the second exactly one wraps. The winding magnitudes
are 2 and 1.

#### Fourth roots with at least one imaginary

Use the three-periodic input x=(X,X) with X_j of unit modulus,
j=0,1,2. The even Fourier group acts on X by a 3 by 3 circulant
unitary E with multipliers (a,b/a,conj b). On inputs (X,−X)
let O denote the analogous 3 by 3 matrix on the first half.
Here

    O=D E† D,       D=diag(1,−1,1),

since multiplying by (−1)^j shifts Fourier frequencies by
three and z_{k+3}=conj z_k. At the periodic inputs the phase
derivative splits into two blocks by the half-turn symmetry.

The even block is the three-site phase derivative of E. It is
invertible at some pure mode since the three multipliers cannot
form a geometric progression. Indeed exactly two are imaginary
and one real, and the only common third and fourth root is 1.

For the odd block, varying the phases oppositely on the two
halves gives the matrix, up to a nonzero real factor,

    M_{rl} = Im( conj((EX)_r) O_{rl} X_l ).

We claim det M is nonzero densely. Write e_r=E_{r0}, o_r=O_{r0}.
In det(2i M) take the coefficient of X₀^{−3} X₁ X₂ X_h
for h=1 or 2. Each of the last two columns must supply a
power of X₀^{−1} from conj((EX)_r). The first must supply
one from conj X₀. Thus the coefficient is

    det[ −conj(o_r) E_{rh},  conj(e_r) O_{r1},  conj(e_r) O_{r2} ].

Suppose e_r have no zeros. Divide each row by conj(e_r).
Both determinants can vanish only if the vector with entries
conj(o_r)²/conj(e_r) annihilates both last columns of E by
ordinary dot product. Indeed take the Hermitian product of
the changed first column with o, the first column of O.
Thus the vector must be proportional to conj e by unitarity
of E. Equivalently (o_r/e_r)² is constant.

This is impossible. Check the first column up to modulation
and a common sign. These transformations preserve the test,
since e_r is a cyclic Fourier sum and o_r=(−1)^r conj e_{−r}
with −r modulo three. Put the real multiplier first and make
it 1. For the two other multipliers equal to i the column
times three is (1+2i,1−i,1−i). The ratios do not have the
same square. With opposite imaginary multipliers the column
times three is (1,1−√3,1+√3), up to reversal, again failing
the test. This also covers conjugation and checks e_r≠0.

Return now to the three-site even map. Near a mode of different
winding magnitude from the invertible one, choose a point regular
for the even readings with odd determinant nonzero. This is
possible by density of both conditions. Its even readings can be
matched in the invertible neighborhood of the first mode by
local inversion. If needed, vary the common even readings on a
smaller open set so **both** odd determinants are nonzero, again
by density on the two inverse branches. The six-site readings
then agree because the two waves are periodic. The winding
magnitudes are 0 and 2 by repetition. Both full derivatives are
invertible. The earlier full-support perturbation now applies in
the full five-dimensional phase space.

This exhausts the four compact multiplier families. The examples
at exceptional multipliers challenge the argument on a potentially
larger set than the orbit actually reached at any finite time.

## Fixed time versus an adaptive choice

The bound (1) applies to both. It does not assume that an optimal
time is attained or that a single fixed choice achieves the
optimal adaptive risk. In fact fix the η from (1) and define
risk to be the left side. At each P, let R(P,t) be the infimum
of the conditional risk over decisions from the second list.
The adaptive infimum equals

    ∫ inf_t R(P,t) dPr(P),

whereas the infimum for a common fixed time is

    inf_t ∫ R(P,t) dPr(P).

To justify measurability, in the conditional infimum use a
countable dense set of continuous decisions returning distributions
over the finitely many answers. Such functions are uniformly
approximable by interpolating rational values in the answer
simplex on refining grids of the reading cube. Continuous randomized
decisions approximate measurable decisions in risk for each fixed
P,t. Indeed take disjoint compact subsets of the answer regions
leaving arbitrarily small probability by regularity of Borel
measures on the cube. Continuous weights equal to one on the
respective compact sets with disjoint supports suffice, assigning
any leftover weight to a default answer. Random decisions
themselves cannot improve the unrestricted optimum by averaging.

Each fixed continuous decision has measurable conditional risk,
continuous in t by dominated convergence. Thus a countable dense
time set suffices for the conditional infimum. Use the first
minimizer among a finite initial segment of this list of actions
at the observed P. Then pass to the limit under the integral.
The same argument at fixed t treats the inner integral in the
second formula. This proves the statements about infima and
arbitrary approximation. No strict ordering between them is
predicted. The lower bound rules out zero for either one.

## Checks and rejection

No numerical pilot. The sign-flip map at five sites arose from
trying to disprove any bound independent of the horizon. The
angles in the four- and six-site controls were chosen during the
analytic checks of the exceptional branches.

Use two independent standard-library calculations without
staged inputs. Write `conjugates.csv` and `controls.csv`.
Use exact integer arithmetic, including rational turns in units
of 2π, and exact radical comparisons where needed.

1. At n=5 and 7 through 150 check the stated coprime exponent
   and negative conjugate test. Enumerate the distinct open
   cosine sign patterns between consecutive zero thresholds
   in φ. Require each to contain a same-sign triple, checking
   the length-three block at n=5. At six verify failure of the
   negative-conjugate test. Check the k to k+n/2 replacement
   at even n. These are arithmetic controls on the proof for
   arbitrary t.
2. Enumerate all choices of a failed harmonic per site at n=3,5.
   Check that the equations over real phase displacements
   leave only constants. Over phases modulo 2π enumerate all
   solutions up to common phase. Require shifts at three,
   shifts with at most one mode flipped at five. One exact
   approach deletes one column fixing ξ₀=0. Take a nonsingular
   square block of the remaining integer matrix. Its determinant
   bounds the denominator by the inverse formula. A second
   method may use integer elimination. Verify the attempted
   five-site counterexample defeats every pure derivative.
3. At n=4,6 take a,b independently through the twelfth roots
   of unity. Classify the singular modes by direct multipliers
   and compare with the stated exception rules. At each
   required scaling test that every scaled harmonic is known
   from the initial list by constancy of z_{k+h} conj z_k.
   Check that the usable modes with all other derivatives
   nonzero have scaled second-difference linear forms spanning
   the two directional coordinates.
4. Verify all explicit mixed-state branch examples. At five
   check every sign-flip mode, the two lists, winds, and kernel
   of the phase derivative. At four check both orientations,
   both signs of the fourth roots, output contrasts and the
   derivative rank. At six check all third-root shifts with
   ab≠1, both candidate ramp signs, the two angles β, winding,
   readings and phase rank for the chosen signs. For each
   fourth-root case with an imaginary entry verify the even
   usability and nonvanishing of at least one of the two odd
   Fourier coefficients by exact calculation. Include the
   failure of that coefficient test when the two groups both
   propagate by the identity as a control on extrapolation.

Retain misses. A missed parameter class, singular required
branch, accidental nodal turn or failure of the uniform compact
argument withdraws the corresponding risk claim. Failure of
a cover for an entire multiplier family need not settle the
question on the particular time orbit. No numerical risk floor,
accuracy rate or explicit optimal strategy is predicted.
