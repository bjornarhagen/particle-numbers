# Local equations and proof

These are statements about a designed, synchronous lattice field. The complete executable update is in [lattice.py](lattice.py). The [report](README.md) distinguishes exact results, numerical checks and limitations. The local update uses diffusion with a driven memory. The direction of coupling to the output ring is one-way.

## 1. Boundary data and the two choices of input

On the periodic unit square let the phase in turns have a lift F on the plane. Its changes on translating by one square are integers a horizontally and b vertically. The only input to the implementation is the sampled direction, represented by its fraction u in [0,1). No lift on the plane is supplied. Choose a periodic N×N mesh, 3≤N≤256. At each node j consider its two neighbors in the positive directions i=x,y. Use

    raw_i(j) = u(j+e_i) − u(j)
    c_i(j)   = −nearest_integer(raw_i(j))
    p_i(j)   = raw_i(j) + c_i(j).

Thus c is a signed crossing of the right-facing phase cut by the shortest angular step. It is −1, 0 or 1. Using fractions in [0,1) fixes the cut endpoint convention. Reject a half-turn tie. This operation compares adjacent directions. It never labels a component. Use one of two launches

    G₀ = N c       signed crossings only
    G₀ = N p       full signed angular steps.

If every true edge change has magnitude strictly below half a turn, p equals that change. A sufficient condition allowing pointwise angle errors η in turns is Lᵢ/N + 2η < 1/2 for each i, where Lᵢ bounds the absolute phase derivative in that coordinate. With errors, p is the difference of consistently perturbed lifts. Its horizontal row sums are still a and its vertical column sums b by telescoping. The raw differences sum to zero on every period. Hence c has those same sums. The spatial mean of either G₀ is (a,b). This identity is for the proof. The local transition has no access to these sums.

A direct sensor for oriented intersection numbers on each edge could also give the net c, including multiple crossings if resolved. The coded shortest-step sensor has no such ability. When the sampled degrees disagree from row to row the mean may even be fractional. There is no general degree promise in that regime.

## 2. Local cancellation and settling

Let L average a site with weight 1/2 and its four nearest neighbors with weight 1/8 each. Opposite boundaries are joined. Initialize R₀=0. At every tick perform

    G' = L G
    R' = L R + G'/M,       M = 16384.

There is one real current and one real memory per direction at each site. This is a distributed average, a standard mechanism. See [Xiao, Boyd and Lall, Distributed Average Consensus](https://web.stanford.edu/~boyd/papers/avg_metropolis.html) for the general setting. The estimates below follow directly for this stencil.

Writing n for the number of transitions, induction gives

    Gₙ = Lⁿ G₀,      Rₙ = (n/M) Gₙ.

Mixing the memory too matters. Integrating a fluctuating local current in an isolated memory could retain an unknown offset. There is no clock variable n in the local rule. One common update and a fixed gain set the relative rates.

L preserves the mean and mixes positive and negative contributions by ordinary addition. Its eigenvalue on grid frequency (j,k) is

    λ = 1 − [sin²(πj/N)+sin²(πk/N)]/2.

All eigenvalues lie between zero and one. Every nonconstant mode is bounded by 1−γ with γ=sin²(π/N)/2. The Euclidean norm of one initial channel over the grid is at most N². Orthogonal removal of the mean cannot increase that norm. At any site the component error from its limiting value is therefore bounded by N² exp(−γn). At K=524288 and N≤256 this is below 4.71×10⁻¹³. For n≥K the memory error is below 1.51×10⁻¹¹ because n exp(−γn) decreases there and K/M=32. This is an exact-arithmetic bound, without roundoff, bias or faulty links.

### What disappears from the original square?

For the full-step launch we can also evolve the input phase itself. In a local lift of the sampled angles use

    φ' = φ + [Gx(j)−Gx(j−eₓ)+Gy(j)−Gy(j−eᵧ)]/(8N).

Neighbor differences commute with the lattice average. Therefore G/N continues to be the phase increment of φ. Each increment evolves by a convex average and remains below the half-turn limit if initially safe. This is the discrete heat equation on a tilted phase with periodic ripple. The corresponding unit directions stay defined. A right-facing contour may become critical and change topology even though the arrow length stays one. The signed-cut launch requires no φ update and represents cancellation of signed currents.

For the two masks write u=6x+9y and λ=λ(6,9). The affine part is stationary. The sinusoidal amplitude is multiplied by λ per tick. The analytic profiles matching the evolved sites are

    fₙ(u) = u−1/2 + λⁿ sin(2πu)/4
    hₙ(u) = 3(u−1/2) − λⁿ sin(2πu)/4.

The second is strictly increasing for every n. It always has three right-facing fractions per period. Each gives three wrapping components. In the first, the middle slope is 1−πλⁿ/2. When it is negative there are three roots per period, rising, falling, rising. This follows from the two extrema, the central root and the endpoint values ±1/2. When it becomes nonnegative there is just the central root. At equality that root is critical. At N=192 the crossover lies between ticks 28 and 29. The piecewise linear contour reconstruction lost the thin pair at tick 27. A finite picture and an analytic interpolation of those same sites need not agree.

For any *fixed* nonzero degree pair, the full-step field eventually has only d=gcd(|a|,|b|) wrapping components in the piecewise linear interpolation. For example if a≠0, all horizontal increments eventually have the same strict sign. The phase on every horizontal row of the triangulated surface then moves strictly in that direction. The level curves are graphs over the vertical coordinate with no folds in that projection, and every crossing of a horizontal scan has the same sign. No closed contractible component is possible. The signed-level argument in the prior review gives exactly d components. If b alone is nonzero, interchange the coordinates. This conclusion is separate from the receiver proof and assumes there is no ambiguity in how vertex hits are joined. Strict monotonicity supplies the continuous graph convention.

For (0,0) no such general disappearance theorem holds. The field .13 sin(2π(2x−3y)) only changes amplitude under the same update, at a strictly positive rate factor on the tested mesh. Its analytic zero set contains two oppositely oriented wraps for every finite n. The receiver can still read zero.

## 3. Fixed complex contact

Put B=32 and D=1/B². The output is a circular shift register of M complex sites, initially zero. At one marked junction read only that site's G and R. Set

    α = 2π Rₓ,       β = 2π Rᵧ
    H = 2−cos α−cos β
    J = (Gₓ sin α+Gᵧ sin β)/B
    Z = D−H + i J.

Each tick shift the register by one position toward index zero, overwriting its last position with Z. This is a directed transport ring with a driven contact that absorbs the old sample, equivalently a delay line whose last and first samples are adjacent for the winding measurement. During filling it need not have a winding. The experiment evaluates a consecutive block of contact outputs in time order. This is exactly its stored state after a full replacement. No winding is inserted at the contact. A ring isolated from the driver with no zeros or discontinuities could never change its degree by continuous motion.

In the ideal uniform limit take G=(a,b) and R=t(a,b) with t=n/M. The contact is periodic in t with period one. For this proof let A=(a,b), r be the Euclidean distance of tA from its nearest integer vector m, and write v=tA−m. Then

    8r² ≤ H ≤ 2π²r².

This follows from H=2Σ sin²(πvᵢ) and 2|vᵢ|≤|sin(πvᵢ)|≤π|vᵢ| for |vᵢ|≤1/2. Assume |a|,|b|≤B. When r<1/(2B), the integer a m₂−b m₁ has magnitude at most ‖A‖r<1. Thus it vanishes. For A≠0, m is parallel to A and v=(t−t₀)A for an exact simultaneous return t₀. Each nonzero term Aᵢ sin(2πvᵢ) has the sign of t−t₀. Since |vᵢ|<1/4 here,

    |J| ≥ 4 ‖A‖ r / B.

In particular H<D and J=0 require an exact return. At every such return Z is positive real and J crosses upward with derivative 2π‖A‖²/B. These are all positive-real crossings. The number of simultaneous returns in [0,1) is d. Indeed write A=d(p,q) with p,q relatively prime. Both coordinates of tA are integers precisely when td is an integer, by the integer linear combination of p and q giving 1. That arithmetic is a proof of the count. There is no coprimality check in the device. With A=(0,0) the contact is the constant D.

### Why a finite ring is enough on this box

For every interval of length 1/M, including the closing interval, the ideal arc and its chord lie in one of four half-planes separated from zero.

* If H stays above 1.25D the real part is below −D/4. If H stays below .75D it is above D/4.
* Otherwise there is a point with H≤1.25D and one with H≥.75D. The distance r can vary by at most √2 B/M=√2/(16B) in the interval. Hence throughout it

      [√(.75/(2π²))−√2/16]/B  ≤ r ≤ [√(1.25/8)+√2/16]/B.

  These endpoints are above .106/B and below .485/B respectively. The same integer vector stays nearest, and J has fixed sign with magnitude above .42D.

Straight interpolation to the chord preserves winding. Even independent vertex errors of complex magnitude ≤D/8 preserve the half-plane proof. The exact settling errors of section 2 cost far less. For componentwise current error e and memory error f, the real error is at most 4πf and the imaginary error at most 2e/B+4πf. For the test with an added constant bias of 10⁻⁷ per current and corresponding accumulated phase drift through 33 laps, take e≈10⁻⁷ and f≈33×10⁻⁷. Their summed bounds are below D/8. Bias accumulated without limit has no such guarantee.

This proves the polygon's ordinary winding is d at every fully settled snapshot, even when the reading position is shifted in time. It assumes the two averages are the intended integers and exact device parameters. The threshold and delay resolution are supplied. An unrestricted bound on labels at fixed M is impossible. A nonsingular M-edge polygon following shortest chords has absolute winding strictly below M/2.

## 4. Transfer and locality

Multiplying every sample by exp(−4πij/M) is an independently chosen minus-two gate. Its continuous degree is d−2. In the tested grid the output polygon retained that degree. Passing to a smaller grid before the next device can lose the original degree.

Here is a separate relay with a sufficient bound. Normalize the ring to unit directions. Let v be the shortest phase changes in turns. Update each local phase by (vⱼ−vⱼ₋₁)/4. This averages the increments with weights (1/4,1/2,1/4). No edge reaches a half turn and the mean remains d/M. After T steps a pointwise deviation bound is

    (M/2) exp(−T sin²(π/M)).

The prefactor deliberately overbounds the initial Euclidean norm. It follows from the same Fourier estimate with the one-dimensional weights. For T=2M² the absolute change across any 64 successive sites is at most 64[32/M+(M/2)exp(−T sin²(π/M))]<.13 turn. Taking every 64th sample is now safe. Copy that 256-site ring along one coordinate and supply an independent six-turn partner on the other. A fresh device will produce gcd(d,6). This is a fixed fanout and a second launch, not automatic reuse of the original state. The shorter observed relay time of 4096 steps has no uniform proof here.

Finally locality costs time. A site whose state changes only from its nearest neighbors has no information about sites farther than n edges after n updates. The fields x+2y and x+2y+s(x), with s a smooth step from 0 to 1 in a strip far from the contact and extended with one extra turn per period, agree near the contact and have answers 1 and 2. The strip can be well resolved. Until its influence arrives, identical local states force identical contact histories. This excludes a size-independent exact early contact reading on arbitrarily wide grids in this class.
