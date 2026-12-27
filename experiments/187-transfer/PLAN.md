# 187 · How can a change inside a block reach the lowest frequencies?

[171](../171-split/) left a split after refinement. With 72 blocks, one pulse per occupied block gave zero turns at time 24. Two equal pulses gave −1. Replacing the first two harmonics of one by those of the other did not exchange the answers. Swapping every frequency up to 72 did.

We want to distinguish two mechanisms. A linear translation-invariant wave can disperse the initial spectrum, altering where the pulses arrive. Spatially varying coefficients can also move a difference between frequencies. How much of the final low-frequency difference can be traced to higher frequencies at launch? Can individual groups of frequencies change the turn when exchanged on their own?

The first question gets an exact algebraic decomposition of the two given grid histories. The second gets new launches with their own complete nonlinear evolution. Both use the actual 72-block mask at q=64 and 128 sites per block, with the centered C and characteristic D updates from [171](../171-split/PLAN.md). Use time 24 as before and compare the baseline turns and minimum chord radii to [171's trials](../171-split/trials.csv). No pilot beyond the archived 171 comparisons informs the predictions.

## What distinguishes the launch spectra?

Let φ(s) be the pulse in a single marked block with 0≤s≤1. The quintic step h(x) obeys h(1−x)=1−h(x), so φ(s+1/2)+φ(s)=1 for 0≤s≤1/2. Thus all nonzero even Fourier coefficients of φ vanish. Its first cosine coefficient is strictly negative. Indeed on [0,1/2] the increasing φ and decreasing cosine have strictly negative covariance, and the cosine has zero mean. Two equal pulses have no odd Fourier coefficients and their coefficient at 2 equals the original at 1.

For global frequencies m=72k the phases of the blocks are identical. The selected 16 blocks therefore reinforce one another. The single pulse has a strong component at 72 and zero at 144, and the double pulse interchanges the roles. This argument concerns the velocity, before a wave has moved.

For C use the sampled initial velocity divided by i. For D use the exact average velocity divided by i on each initial characteristic base, of width h centered at the first odd-layer site. These are the real arrays v determining the first steps 1+i d(1−g)v and 1+i dρv respectively. Here d is the method's own tick length. In both arrays the zero coefficients above survive at finite q because half- and quarter-block shifts preserve the sampling rule. For D, summing over blocks at the same offset turns the crossing of a block boundary into the corresponding periodic cell average on one marked block, with the constant background removed at nonzero frequencies. Expect the nominal zeros at 72 and 144 below 10⁻¹¹ and both strong magnitudes above one with the DFT divided by the number of sites.

## Separating the exact difference into contributions

Let X denote the single-pulse field and Y the double-pulse field. Use M for the identity in C and the nearest-neighbor average onto the next staggered layer in D. In each case write a tick as

    X_new = L X − b X_old + ω f(MX),       f(x)=(1−|x|²)x.

Here L is the linear stencil including its coefficient. In C, L=(2+d²Δₕ)/(1+g), b=(1−g)/(1+g) and ω=d²/(1+g). In D, L=(1+ρ²)M, b=ρ² and ω=d²ρ. The difference Z=X−Y obeys

    Z_new = L Z − b Z_old + ω (A MZ + B conjugate(MZ)),
    A = 1−|MX|²−|MY|²,           B = −(MX)(MY).

This is exact by expanding f(MX)−f(MY). Once the two histories are fixed this is a real-linear update. Split Z at the first tick by absolute frequency |m|. Use the following disjoint bands in cycles per ring, each including both signs.

    0…2     3…18     19…36     37…69     70,71,73,74
    72      75…141   142,143,145,146     144     147 through Nyquist

Evolve each band difference Z_j with the same measured coefficients A,B. Their sum must reproduce Z to roundoff. Let P project to |m|≤2. In this subspace write A=a+A′ and B=b₀+B′ using spatial averages a,b₀ at each tick. The projected update for each Z_j is

    (P Z_j)_new = L (P Z_j) − b (P Z_j)_old
        + ω [a M(P Z_j) + b₀ conjugate(M(P Z_j))]
        + ω P[A′ MZ_j] + ω P[B′ conjugate(MZ_j)].

M and L are diagonal on spatial harmonics. In coordinates using each layer's actual spatial origin, the multiplier of M in D is cos(πm/n), n=72q. Complex conjugation exchanges +m and −m. Thus the first two lines cannot transfer a high frequency to this subspace.

Track the final value of each term in the low subspace by linear superposition. Keep the homogeneous response to the low initial difference separate. Propagate the last two terms in separate accumulators indexed by source band, coefficient A′ or B′ and time of application. Use time intervals cut at 1,2,4,6,8,10,13,18. An impulse at a boundary belongs to the interval starting there. The source time is the current layer time. In D continue through the first even layer above 24 and interpolate between even layers, as in 171. Include any sources needed for that interpolation in the last interval.

## Tests of transfer

For each resulting final contribution V save its norm and the signed fraction

    s(V) = Re ⟨PZ(24),V⟩ / ‖PZ(24)‖².

Use spatial mean square, equivalently the sum of squared moduli of normalized Fourier coefficients. Require nonzero denominator. Fractions must sum to one. Negative and larger-than-one values are possible. A band's total sums its signed fractions across all times and both channels. Include the homogeneous response in the lowest band. This procedure measures an exact decomposition **conditional on the two original histories**. The spatial averages can themselves depend on all bands. Neither the choice of projection nor this assignment of feedback to the two channels is unique.

* Predict at least .95 of the final squared difference lies in |m|≤2. Require the physical-grid difference reconstructed by summing the ten propagated bands to agree within 10⁻⁵ in maximum absolute error on every tick. Require final low-mode reconstruction in mean square norm within 10⁻⁵ and the sum of signed fractions within 10⁻⁵ of one. A failure withdraws the affected attribution.
* Predict that bands starting above frequency two account for a combined signed fraction over .5, and that the ten launch bins together receive over half their total **absolute** source weight before time 4. For the latter divide the sum of |s(V)| over all bins, intervals ending by 4 and both variable channels by the same sum over all intervals. Exclude the homogeneous term from this time statistic.
* Predict that the magnitude of the signed fraction from 72 alone exceeds that from 144 alone. Report the corresponding comparison with the two groups of four nearest frequency neighbors separately. Require each of the three directional predictions above on all four baseline runs to count it as robust here. Report changes in the actual values under refinement even if the predictions hold.

## Interventions on the original nonlinear dynamics

At each method and resolution exchange the Fourier coefficients of v at the following sets of absolute frequencies. For D use its own exact cell-average inputs. These methods can differ in sampling and in how the highest frequencies alias. Save both directions of each swap.

| Type | Sets, one intervention per entry |
|---|---|
| Cumulative controls | 0…2, 0…36, 0…72 |
| Single frequencies | 72, 144 |
| Four nearest neighbors | 70…74 except 72, 142…146 except 144 |
| Five consecutive | 70…74, 142…146 |
| Matched width shifted down | 65…69, 137…141 |
| Two windows combined | {72,144}, both groups of four neighbors, both five-frequency groups |
| Wider bands | 3…36, 37…72 |

All new trajectories use f itself, with no coefficients borrowed from the original pair. Each swap preserves the sum of the two initial squared velocity norms. It need not preserve either individual energy or the velocity histogram. Record the size of each intervention. Controls matched by number of modes need not be matched by energy.

1. Predict the previous C answers for the cumulative cutoffs, in order (0,−1), (−1,−1), (−1,0), with the first entry starting from X. Predict the same for D.
2. Predict swapping 72 alone changes at least one of the two turns. Predict swapping 144 alone changes neither. Predict exchanging the two groups of five together reproduces both answers of the cumulative 0…72 swap, while neither shifted five-frequency control changes a turn. Test the neighbor-only and wider-band alternatives separately. Count disagreement between methods or resolutions as failure of the corresponding robust prediction. Report any case reversing a large signed contribution without changing an integer or changing an integer despite a small contribution.

Save `launch.csv` with the normalized launch spectra and band sizes, `balances.csv` with the trajectory and reconstruction tests, `contributions.csv` with the signed terms, and `interventions.csv` with the terminal turns, minimum chord radii and swap sizes. Use binary64. Check the bounds and signed sums independently. Require a separate full replay with the low-mode contributions computed using the backward adjoint or equivalent independent propagation, and an independent winding counter. Require matching turns and final radii within 10⁻⁵. Compare each contribution's signed fraction and norm to absolute or relative tolerance 10⁻⁴. Mark unresolved if a terminal chord comes within 10⁻⁶ of zero. This test targets mechanisms in the two grid evolutions at one finite time. It cannot certify a continuum result or permanence.
