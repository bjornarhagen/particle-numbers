# 280 · Three snapshots without Fourier powers

In [275](../275-movie/) we knew the intensities of the Fourier
modes. Remove that information. Measure only site intensities at
chosen times, using identical copies with known dynamics and
exact readings. For every n≥3 predict the following rule.

* With **at least three occupied Fourier modes**, all states can
  be identified up to a common phase exactly when the twist is
  nonresonant. Two fixed times and a third chosen from their data
  suffice. In particular, no twist is needed at odd n.
* For the proposed first two times one list can still leave
  **every possible regular winding**, even with every mode occupied.
  We study arbitrary second times separately.
* An integral resonance index defeats identification even with
  every Fourier mode occupied and the entire movie observed.
  With fewer than three occupied modes the movie alone can
  fail at every twist.
* Three snapshots have a uniform accuracy guarantee on compact
  classes bounded away from sparse signals, for fixed nonresonant
  twist and n. We give a quantitative comparison using n fixed
  frames, including two unavoidable losses of accuracy.

This [differs from the continuous free ring in 201](../201-movies/).
There the frequency band has two ends. The largest separation
between occupied modes first gives one isolated product.
Here frequencies wrap. All n products at a separation can
contribute at once. We still use the same principle of recovering
missing magnitudes from three occupied modes.

## What a movie gives

Use [275's notation](../275-movie/PLAN.md#recovering-products-from-frames).
Take a unit vector a of Fourier coefficients. The observed
wave and the resonance index are

    θ=2π/n,    E_k=2−2cos(θk+φ),    c=n/2−nφ/π,
    x_j(t) = Σ_k a_k exp(iθkj−iE_kt)/√n.

All subscripts are cyclic. Keep the convention fixed, including
site labels. When the polygon through x_j(0) avoids zero,
count W as in [274](../274-shifts/).

The spatial transform of the readings, for 1≤h<n, gives

    Σ_j |x_j(t)|² exp(−iθhj) = Σ_k a_{k+h} conj(a_k) exp(−iΔ_{h,k}t),
    Δ_{h,k} = E_{k+h}−E_k = 4 sin(πh/n) sin(θk+πh/n+φ).

For k≠l the two gaps coincide exactly when k+l+h≡c modulo n.
If c is nonintegral all n gaps for fixed h are distinct. Therefore
the movie gives every off-diagonal product by linear independence
of exponentials. Indeed n frames at 0,1/2,…,(n−1)/2 suffice.
The Vandermonde nodes exp(−iΔ/2) are distinct since |Δ|≤4.

Write P=aa†. With at least three occupied modes the nonzero
off-diagonal products reveal the whole support. For any three
distinct occupied indices,

    P_ii=P_ij P_ki / P_kj.

This recovers P, hence the ray. A single occupied mode always
gives uniform sites. With two modes the product fixes the relative
phase and the sum of squared magnitudes is known. Interchanging
the magnitudes on those two modes preserves the whole movie.
These describe the entire sparse ambiguity at nonintegral c.
For example interchanging 3 and 1 on modes 0 and 1 gives regular
windings 0 and 1 by the polygon estimate below.

If c is integral, (Ja)_k=conj(a_{c−k}) gives exactly the same
movie since E_{c−k}=4−E_k. Indeed

    x_j(t, Ja)=exp(iθcj−4it) conj(x_j(t, a)).

Use distinct positive amplitudes at all frequencies, for instance
a_k proportional to k+1. At n≥3 at least one pair is interchanged
and J gives a different ray. No amount of temporal sampling can
give a universal guarantee here.

## When do two frames always give a finite list?

Use [272's two-basis theorem](../272-adaptive/PLAN.md#when-do-two-bases-always-leave-a-finite-list).
An unrestricted pure state always has at most

    r = binom(2n−2,n−1)

candidates if every square minor of the transition matrix is
nonzero. One zero minor suffices to produce a continuous ambiguity
on some data. Take the first frame at 0. After removal of the common
factor exp(−2it), the propagation matrix is exp(itA), with entries

    A_{j+1,j}=exp(−iφ),     A_{j−1,j}=exp(iφ)

and zeros elsewhere. For increasing k-subsets I,J the minor is
the I,J entry of the kth exterior power. Differentiating a wedge
gives the exponential of it times the additive generator A_k
moving one of k occupied sites by one step without collision.
Each step across the cut from n−1 to 0 or back has an extra
factor (−1)^{k−1}, from sorting the sites again.

### Shortest paths and the median

Orient the edges forward, j to j+1. Write f_j for the net number
of forward crossings on this edge along any path from J to I,
and w=f_{n−1}. Conservation gives

    F_j=Σ_{a=0}^j ([a∈J]−[a∈I]),      f_j=F_j+w.

The shortest length is

    L=min_{w∈ℤ} Σ_j |F_j+w|.

Necessity follows by counting all crossings. For sufficiency,
take w the negative of any integer median. This minimizes the
sum by pairing largest and smallest values inward. Every such
median occurs among the F_j, because they change by steps of at
most one. Therefore at least one edge has zero flow. Orient the
other edges by the signs of the required flows.

While any flow remains there is a directed path from a source
to a sink, since the directed graph has no cycle. The difference
of current and target occupancy equals the remaining outgoing
flow minus incoming flow at every vertex. Hence the source is
occupied and the sink empty. On the path move an occupied site
into the next vacancy and reduce that flow by one. Conservation
persists. At exhaustion we reach I after precisely L moves.

At odd n there is one such w. At even n there are at most two,
and when tied the two w are consecutive. Also

    L≤⌊n/2⌋²,

since the range of F is at most |J∖I|≤⌊n/2⌋ and there are
⌊n/2⌋ paired extremes.

### No hidden sign cancellation

Put D=Σ I−Σ J. The sum of signed steps is D+nw. The parity
of the number of steps through the cut equals the parity of w.
Let N_w count shortest paths with that w. In the entry of
A_k^L the coefficient, after removing the common phase exp(−iφD),
is

    Σ_w (−1)^{(k−1)w} N_w exp(−inφw).

Every minimizing w contributes a positive count by the construction.
For odd n the absolute value is at least 1. For even n and
nonintegral c it is at least |sin(nφ)|>0. Indeed with two terms
divide by the first term's unit phase and use the imaginary part.
Thus there is no need to exclude further exceptional twists.

Call that lower bound s, equal to 1 for odd n. Set

    m=⌊n/2⌋,       t★=s / [4 (2n)^{m²+1}].

For 0<t≤t★ all minors are nonzero. At most 2n unit steps are
possible at each stage, so the absolute Taylor remainder after
multiplication by L!/t^L is bounded by

    exp(2nt) (2n)^{L+1} t < s,

using exp(2nt)≤1/(1−2nt)≤4/3. This also covers L=0 and
the determinant of the whole matrix. Analyticity gives the same
finite-list guarantee outside a discrete set of frame spacings.

At even n and integral c, two frames have a continuous ambiguity
for some unrestricted data for **every** spacing.

* If exp(inφ)=−1 the entry from 0 to n/2 is identically zero.
  Reflect each walk about 0. The two signed lengths are opposite
  odd multiples of n/2, so their phases cancel.
* If exp(inφ)=1 the twist can be removed from A by diagonal
  phases. At zero twist reflection fixes columns 0 and n/2
  and exchanges rows 1 and n−1. This 2 by 2 minor is zero.

This finiteness criterion includes all pure states. In particular
it makes no support promise for the continuous families.

## One more snapshot

At a nonintegral c use 0 and t★. Keep the candidates with at
least three occupied modes. For any two distinct ones some spatial
harmonic h of the intensities differs as a function of time.
Its real or imaginary part gives a nonzero real trigonometric
sum with frequencies among the n absolute gaps at h.

On [0,3/4] this sum has at most 2n−1 distinct zeros. To see
this, use a product of the operators D²+ω² over the distinct
positive frequencies and one D for a constant if present.
Here D denotes the time derivative. This product has order
at most 2n and kills the sum. Each second-order factor has
a positive solution y=cos(ω(t−3/8)), since ω≤4 and 3/2<π/2.
Thus

    (D²+ω²)f = (y² (f/y)′)′ / y.

By Rolle's theorem each factor loses at most its order in
distinct zeros, unless it kills the function. A nonzero function
killed by an individual factor has fewer zeros than that order,
by the same formula. Applying factors up to the first annihilation
proves the bound.

Both original frames already give zeros. Hence take this menu,

    B=1+(2n−3) binom(r,2),       t_j=1/4+j/(2B),       1≤j≤B.

Each pair forbids at most 2n−3 entries. Choose any remaining
one after seeing the list. [272](../272-adaptive/) explains how
to obtain the list in principle. This counting bound can be very
large. We give no efficient algorithm or finite-precision method
for making exact equality decisions.

### How many turns can the first two frames still hide?

Fix uniform initial site intensities. At a pure Fourier mode k
perturb the angles by a small real vector u of mean zero,

    x_j(0)=exp(iθkj+iu_j)/√n,      û_h=Σ_j u_j exp(−iθhj)/n.

In the first variation of the harmonic h≠0 of the second frame
only two products contribute, with Fourier amplitude variations
i û_h and −i û_h. Thus the derivative on û_h is multiplication by

    i [exp(−iΔ_{h,k}t)−exp(−iΔ_{h,k−h}t)].

The difference of gaps is

    8 sin²(πh/n) cos(θk+φ).

Nonintegral c excludes zero cosine. The derivative is nonzero
at t★ since the absolute phase difference is less than 2π.
These conjugate-symmetric multipliers therefore give an invertible
map in n−1 real coordinates. By local inversion there is a common
neighborhood of the uniform second frame in which **every**
mode gives one nearby solution. Require all Fourier coefficients
nonzero. This holds on a dense open subset of each input patch
since each coefficient is a nonzero trigonometric polynomial
in the independent relative phases. Local inversion transfers
the condition to dense open subsets of the common neighborhood.
Their finite intersection is still dense open.

Each integer |W|<n/2, with either sign when nonzero, occurs on
a regular polygon in this list. Indeed the mode W modulo n has
constant principal increment 2πW/n, strictly between −π and π.
Small perturbations preserve this. No regular polygon can exceed
that range. The opposite mode at n/2 for even n needs no winding
claim. This gives a severe ambiguity despite the finite list.

## Stability and two obstructions

Fix n, nonresonant twist and a threshold η>0. Restrict to states
with at least three Fourier magnitudes ≥η, a compact class up to
phase. Use the ray distance

    d(a,b)=√(1−|a†b|²).

For every requested positive accuracy there is a positive
tolerance for all three frames giving that accuracy. Use ℓ¹
distance between intensity lists at each time. Keep every state
in the class consistent with the first two measurements within
the tolerance. Choose a third time whose readings for every pair
at least the requested distance apart differ by more than twice
the tolerance. This limits the diameter of the final set.
If arbitrarily small tolerances failed, take witnesses, one such
pair per menu entry, along a sequence of failed initial data.
By compactness take simultaneous limits. Every pair then has the
same two initial readings shared across the menu and agrees
exactly at its assigned third time. This contradicts separation
of that exact list.

### An explicit bound for n fixed frames

For the frames at spacing 1/2 let δ be the maximum ℓ¹ difference
between corresponding frames. Define

    z_{h,k}=exp(−iΔ_{h,k}/2),
    C=max_{h≠0,k} 2^{n−1} / ∏_{l≠k} |z_{h,k}−z_{h,l}|.

Every off-diagonal entry of T=aa†−bb† has magnitude at most
e=Cδ. Indeed the spatial transform gives error at most δ per
harmonic and frame. The kth Lagrange polynomial in the nodes
has coefficient absolute sum bounded by C. Its coefficients
extract the kth product from those successive frames.

Choose three indices with |a_k|≥η. At least one has |T_kk|≤2e,
since otherwise the 3 by 3 principal submatrix has a strictly
dominant diagonal and is invertible, impossible at rank ≤2.
Indeed a null vector could not have a nonzero component of
largest magnitude. This row of T has Euclidean norm ≤√(n+3)e.
For distinct rays the two nonzero eigenvalues of T are ±d
by its trace and squared trace tr(T²). Thus T² is d² times
the orthogonal projection onto span(a,b). The row norm is at
least d|a_k|, giving

    d(a,b) ≤ √(n+3) C δ/η.

Only a needs the threshold here. Near a resonant φ₀ the bound
C grows at most as a constant times 1/|φ−φ₀| for fixed n.
Indeed each gap collision has just two members by the sine
identity. Their sine derivatives are opposite and nonzero,
so the node separation has a simple zero in φ.

### Why some precision losses cannot be removed

* For 0<u≤1/4 use the amplitudes (3,1,u) and (1,3,u) on
  modes 0,1,2, divided by √(10+u²). They have ray distance
  above 7/10. Their ℓ¹ frame difference is at most
  8u/(10+u²) at **every** time by canceling the two large
  modes' mutual product. This is proportional to their
  third magnitude. The first polygon stays in the right
  half-plane. The second at u=0 bounds a regular n-gon
  centered at 1 with circumradius 3 before scaling. Every
  edge is at distance at least 3cos(π/n)−1≥1/2 from zero.
  The small third term moves each point on an edge by at
  most u. Hence their windings stay 0 and 1, both well
  away from a singular edge.
* Use the full-support a,Ja example at resonance φ₀. Keep the
  same states while varying φ. Each energy changes by at most
  2|φ−φ₀|, so each evolved unit vector moves at most
  2|t| |φ−φ₀| in Euclidean norm. The ℓ¹ intensity difference
  from moving one vector is at most twice that norm by
  Cauchy-Schwarz. Thus the two states' frames differ by
  at most 8|t| |φ−φ₀|, even though their ray distance remains
  fixed and positive. This obstructs uniform recovery on
  bounded observation windows near resonance.

These examples address the two factors separately. The proof
does not assert joint sharpness or a quantitative rate for the
adaptive menu. Winding decisions additionally require a margin
from polygons through zero.

## Checks and rejection

No pilot runs. The short-time calculation and the two statements
about accuracy motivated the following exact checks. Use two
standard-library implementations with no inputs.

1. For n from 3 through 8 enumerate all I,J for
   1≤k≤⌊n/2⌋. The complementary minors have the same absolute
   value by unitarity and the inverse minor formula. In
   `minors.csv` record masks, shortest length and signed
   coefficients indexed by w with exp(−iφD) removed.
   Compare shortest paths of the exterior generator with a
   determinant expansion on the single-particle circle.
   For a permutation assigning starts to ends, take all
   shortest arcs including both choices at a tie. No unrestricted
   ensemble of walks has fewer than L steps by conservation.
   Thus only shortest arcs of total length L contribute to
   the coefficient at that order. For arc lengths l_j weight
   by the permutation sign times L!/∏ l_j!, sorting terms by
   net wrap. Require precisely the predicted exponents, signs
   and bound on L.
2. In `controls.csv` include exact leading-term and tail checks
   at exp(inφ)=1 for odd n and i for even n. Test cancellation
   at the two exceptional even-ring minors at exp(inφ)=1 and
   −1, respectively. As a control on extrapolation predict
   that at least one other tied minor through n=8 has unequal
   path counts, so opposite signs alone need not cancel.
3. For n from 3 through 24 take φ=0, π/(4n), and each
   φ=π/2−πc/n for c=0,…,n−1. Compare the exact gap groups
   using rational angles modulo 2π with the predicted index
   rule and check the multiplicities and the nonzero slopes
   of the ties. Compare the two-gap derivative test with the
   predicted vanishing cosines. Verify the short-time bound
   for these derivatives, the menu counts and the full-support
   J counterexamples.
4. On three sites at φ=0 take initial sites proportional to
   (1,1,i) and (1,1,(−3+4i)/5). Verify all modes occupied
   and identical frames at 0 and π/6. Verify every minor
   at π/6 nonzero. Predict the last site's probabilities
   at π/3 are 17/27 and 109/135 respectively. This tests
   separation at a wider spacing than required. Check
   the near-sparse swap at u=1/4 and 1/64 by exact products,
   distances and the polygon bounds.

Retain misses. An incorrect minimum length, sign, cancellation
condition, zero bound or compactness argument withdraws any
affected recovery claims. An incorrect stability estimate
affects its own claim. Failure of the unequal-count forecast
or the illustrative three-site pair need not affect the proof.
The tests do not address mixed states, finite-shot efficiency,
unknown dynamics or unlabelled sites.
