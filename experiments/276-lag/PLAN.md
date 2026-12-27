# 276 · A binomial distribution of hidden turns

Use the ring and all labelled site and Fourier intensities of
[274](../274-shifts/). Join the complex samples by straight edges in
increasing site order. Count states up to a single common phase.
For **every** n≥2 we predict an open set of strictly positive data
with exactly 2ᴹ compatible states, M=⌊n/2⌋. Every one is regular.
Set b=⌊(M−1)/2⌋. When n≥4 the number with winding w is

    2 binom(M−1, w+b),      −b ≤ w ≤ M−1−b.

Thus the same list can hide M consecutive turn counts at prime
lengths too. For example n=13 predicts 64 states with six different
turn counts. At n=3 predict one state with W=1 and one with W=0.
At n=2 predict two states with W=0.

This is a count of solutions. It assigns no physical distribution
to the unknown states. Nothing requires observed data to be sampled
uniformly in our small open sets. We make no maximality claim.

## Coordinates for the data

Use the unitary transform X of 274 with the negative exponential.
Take compatible total intensities, meaning the two measured lists
sum to the same positive number. Normalize both lists by the
intensity at site zero and take x₀=1. Fix 0<ε≤1/(128n). Use coordinates

    |x_j|=ε r_j,       1≤j<n,
    p_l=Σ_k |X_k|² exp(2πi l k/n)/ε,       1≤l≤M.

Here |X_k|² already includes the normalization. The first list
fixes the sum of Fourier powers. All omitted nonzero lags are
conjugates, and p_M is real for even n. By Fourier inversion these
coordinates determine the two lists and vary continuously in both
directions for positive data. Equivalently

    p_l=Σ_j conj(x_j) x_{j+l}/ε.

Take δ=1/1024. Include the boundary of the coordinate box

    |r_j−a_j|≤δ,       |p_l−q_l|≤δ,

with a_j=1 except a₂=5 at n=3. For l≥1 put

    U_l = (−3+4i)/5 for odd l,    U_l = −i for even l.

For n other than three set q_l=1+U_l at every paired lag 2l<n.
At the single unpaired lag 2l=n use q_l=2 Re U_l. At n=3
use q₁=U₁+5i.

The bounds below show every such input works, so the interior
gives a nonempty open set even relative to arbitrary normalized
lists with equal totals. The positive site coordinates are built
in. Every Fourier amplitude is nonzero since the sum of magnitudes
at all other sites is at most ε(n−1)(5+δ)<1.

## Exactly two choices at every lag

Put x_j=ε r_j z_j off site zero with |z_j|=1. Separate the terms
involving site zero, using all subscripts modulo n. For each lag l
write β=a_{n−l}, either 1 or 5. Then

    p_l=z_l+β conj(z_{n−l})+D_l(z),
    D_l(z)=(r_l−1) z_l + (r_{n−l}−β) conj(z_{n−l})
            + ε Σ_{j≠0,n−l} r_j r_{j+l} conj(z_j) z_{j+l}.

At 2l=n the first two main terms are 2 Re z_l and D_l is real.
Give the torus of phases the maximum of the ordinary complex
distances. The sum of absolute multipliers in the last term is

    T≤(1+δ)²/128 for n≠3,       T≤(1+δ)(5+δ)/384 for n=3.

Each is less than 1/75. Consequently s_l=p_l−D_l(z) stays within
3δ+T<1/60 of q_l. It is Lipschitz in z with constant at most
2δ+2T<.03 by subtracting products of unit factors.

### Invert the two leading terms

Work on the larger disks |s−q_l|≤1/50. For a paired lag solve

    u+βv=s,      |u|=|v|=1.

The cosine of the angle between u and v is

    (|s|²−1−β²)/(2β).

At the center its absolute value is at most 3/5 when β=1 and
4/5 when β=5. The squared modulus |q_l|² is 4/5 or 2 for β=1,
and 34 for β=5. Bound the change in the cosine by
(2|q_l|+1/50)/(100β), using |q_l|≤3/2 or 6 respectively.
Its magnitude stays below 5/6. Thus the circles intersect at two
points. The solutions are smoothly distinguished by the sign of
Im(conj(v)u). Indeed write

    B=|s|²+1−β²,        L=4|s|²−B²,
    u=s (B±i√L)/(2|s|²),        v=(s−u)/β.

The two columns of the derivative of the sum in angle coordinates
are iu and iβv. Their sine separation has magnitude greater than
1/2. The inverse matrix rows have norms less than 2 by the two
dimensional determinant formula. At the unpaired lag the inverse
of 2 cos θ=s has two choices, distinguished by the sign of sin θ.
Again |cos θ|<5/6 and each angular derivative in s has magnitude
below 2. Integration along a segment in a disk bounds every angle
change by twice the input change, and likewise each unit-vector
change.

### Put the interactions back

Choose one of the two branches independently for every lag.
For each z compute s_l and apply the chosen inverse. Place u at
site l and conj(v) at n−l, or use the unpaired choice at l.
This maps the torus into itself with Lipschitz constant less
than .06. Therefore each branch has exactly one fixed point.
Successive differences decrease geometrically, so the iterates
are Cauchy in the closed torus and their limit is fixed. The
same bound forces two fixed points on a branch to coincide.

Every fixed point solves the full equations. Conversely any
solution must select one of these branches uniquely at every
lag. Hence the total is exactly 2ᴹ. Relative to the inverse at
q_l the fixed point angles change by at most 1/30.

## Why the counts are binomial

For n≠3 label the two inverse choices by a bit d_l. Give bit
zero to (u,v)=(U_l,1) at the center and bit one to the swap.
At the unpaired lag use U_l and its conjugate, respectively.
Let α=arcsin(3/5), with 3/5<α<π/4. The nonzero center angle is
π/2+α at odd lags and −π/2 at even lags on the first arm, which
runs from site zero in increasing order. On the reverse arm
the corresponding site phase is negated.

On either arm there is a wrap between adjacent indices l and
l+1 exactly when both nonzero phases lie on that arm. Here a
wrap means that an ordinary difference of chosen angles leaves
(−π,π) and must be corrected by 2π or −2π. Run around the whole
ring in increasing order. Identical bits give one wrap, contributing
+1 to W if l is odd and −1 if l is even. Indeed when l is odd
the difference between occupied angles is −π−α. When l is even
it is π+α. The reversed travel on the other arm cancels the
negation of the angles there. Opposite bits give no wrap.

The first and last edges at site zero never wrap. For odd n
the remaining middle edge has one phase zero, so gives no wrap.
For even n the last site of both arms is the same. Its angle
is the alternating angle for bit zero, its negative for bit one.
When the preceding pair and this bit agree, exactly one of the
two edges gives the same wrap as above. When the bits differ
the two nonzero angles on one edge have the same sign, and
the other edge starts or ends at angle zero. Neither wraps.

All center differences are separated from ±π by at least
min(α,π/2−α)>3/5. Thus moving each angle by at most 1/30
preserves regularity and all these wraps. The uncorrected
differences telescope to zero. This yields

    W=Σ_{l=1}^{M−1} (−1)^{l+1} [d_l=d_{l+1}].

The M−1 indicators are independent binary choices in the sense
that every assignment occurs twice. The first bit and the indicators
determine the remaining bits. Complement the indicators at even l
and subtract b. The sum now gives the binomial count above. At
n=2 the sum is empty.

### Three sites

Here equal weights would let the two unperturbed branches merely
swap. Swapping amounts to conjugation and reversal on the two
outer sites and preserves W. Choose unequal radii instead.

At q₁ take u=U₁ and v=i for bit zero. The directions 1,u,conj(v)
give W=1 since the middle difference is −π−α. Bit one reflects
both u and v about the line in direction q₁, by sending each
z to q₁ conj(z)/conj(q₁). Write arg q₁=π/2+γ, γ=atan(3/29).
The new angles for u,v are

    π/2−α+2γ,    π/2+2γ.

Both are positive and their sum is π−α+4γ. The gap α−4γ is
greater than 3/5−12/29>.18. Hence this branch has W=0.
The same 1/30 changes per angle preserve both counts.

## What guided the tests

The examples of 274 left open whether ambiguity survives perturbing
all the measured numbers. The dominant site suggested first ignoring
every product between two weak sites. In that approximation each
nonzero lag leaves two choices. The uniform ε ceiling, δ and the
iteration targets below come from the preliminary bounds on these
products, the separation of inverse choices and their contraction.
The alternating angles and the unequal n=3 weights were selected
during the analytic derivation. No numerical pilot was used.

## Exact tests

Use two standard-library implementations with no inputs. Write
`controls.csv` and `cases.csv`. Check every constant used in the
inequalities by exact arithmetic or elementary rational bounds.

1. Enumerate all 2ᴹ choices at every n from 2 through 24 on the
   **center inverse** at q. Use exact Gaussian rational numbers.
   Compare winding by oriented ray crossings with the bit count
   and the predicted frequency of each integer. Check the
   exceptional n=2 and n=3 cases separately. Require the distance
   |z_j+z_{j+1}| between each center direction and its neighbor's
   opposite to exceed 1/10. The common site has z₀=1.
2. At n=2 through 13 and n=17 take ε=1/(128n). For each
   t=−1,0,1 set

       r_j=a_j+t (−1)ʲδ,        p_l=q_l+t δ (3+4i)/5,

   replacing (3+4i)/5 with 1 for an unpaired lag.
   For every bit pattern start at the center directions, then
   perform 12 simultaneous iterations of the map above. Use
   rational operations, flooring the square root of L at spacing
   2⁻⁸⁰ before use. At the unpaired lag use the same rounding for
   √(4−s²). Round each resulting coordinate to the nearest multiple
   of 2⁻⁴⁸ with ties up. Require all inverse calls inside the larger
   disk with positive discriminants. Save the final directions
   as pairs of integers in units of 2⁻⁴⁸.
3. Independently verify each saved candidate against the *full*
   cyclic autocorrelations, including the omitted conjugate lags.
   For every coordinate require ||z′_j|−1|<r=2⁻⁴⁰ and require
   every complex lag error, after dividing by ε, below 4r.
   Require the correct strict branch signs and the predicted
   winding by testing the saved polygon separately. Require each
   saved direction within 1/20 of its corresponding center on that
   branch. Use the measured site lengths times the saved directions
   for the candidate. Do not require the rounded vector to solve
   the equations exactly.

   These checks give a posteriori bounds on the directions.
   Normalize each z′_j onto the unit circle, moving at most r.
   The main terms in each lag change by at most 6r. The remaining
   change is bounded by [2δ+(2+r)T]r. Thus the normalized lag
   residual is less than 15r. The signs of Im(conj(v)u), or Im u
   at an unpaired lag, survive normalization. The normalized
   leading sum on this branch stays in the larger disk because
   1/60+15r<1/50. The inverse bound shows that a single iteration
   moves the normalized directions by at most 30r. The geometric
   sum gives distance from the saved directions to the true ones
   at most

       r+30r/(1−.06) < 2⁻³⁴.

4. Two negative controls. First use the unmodified center inverse
   as a solution for the finite n=3 center test. Predict an error
   greater than 1/100 in lag one divided by ε, for both choices.
   Next for every n from 4 through 24 use r_j=1, ε=1/(128n),
   p₁=9/4 and all other independent p_l=0. Verify both lists
   strictly positive with equal sums, yet impossible. Indeed
   Fourier powers from inversion times n are at least
   1+(n−1)ε²−2ε(9/4), while any state would give
   |p₁|≤2+ε(n−2).

Retain misses. A failed iteration forecast can leave the analytic
bound intact. A wrong branch count, loss of regularity, failure of
the contraction or missed state withdraws the dependent results.
The tests address an explicit family of small site amplitudes.
They give no worst-case frequency of these ambiguities outside it.
