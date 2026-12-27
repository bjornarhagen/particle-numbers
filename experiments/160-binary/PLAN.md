# Binary marks with a long shared history

Can a ring of binary marks produce different continuum windings even when every short observation agrees? Keep the smooth pulse shape from [138](../138-refine/), mark fraction 2/9 and subtracted mean 1/9. Change the physical slot width, length, gain and damping. Compare each fine pulse sequence with a smooth velocity of known winding. The integer conclusions require the indicated continuum certificates.

## Three masks with the same short windows

Let v be a smooth real velocity of mean zero on a ring of length L, and let G > 0 satisfy |v| ≤ G/9. Start with u = 1 and a purely imaginary velocity. The smooth comparison has velocity i v.

| Smooth study | L | γ | v(x) | G |
|---|---:|---:|---|---:|
| [153](../153-odd/) | 2π | .061 | 5 sin x + 2 sin(2x) | 63 |
| [156](../156-persist/) | 8π | .5 | 2 sin(x/4) + sin(x/2) | 27 |

Choose N divisible by nine. Divide the ring into N equal blocks. Divide each block into M slots for any positive integer M. All M slots in a block get the same bit. Put

    p(x) = 2/9 + 2v(x)/G,
    P_j = (N/L) ∫₀^(jL/N) p(x) dx,
    b_j = floor(P_{j+1}) − floor(P_j)    for 0 ≤ j < N.

These are bits since 0 ≤ p ≤ 4/9. There are exactly 2N/9 occupied blocks and no two touch, including around the seam. Indeed P_N = 2N/9, so the floor differences continue periodically, and every two-block increment of P is at most 8/9.

The second mask reflects the first about zero. For the third take occupied blocks 0 and 4 in each period of nine. This third mask is symmetric under reflection, has the same mark count, and likewise has no touching occupied blocks.

**Every cyclic word histogram through width M+1 agrees on all three masks.** Starting in any slot, a word of that length sees at most two consecutive blocks. The ordered pairs 11,10,01,00 have counts 0, 2N/9, 2N/9, 5N/9. For each starting offset inside a block the ordered pair determines the whole word. Thus any distribution of a fixed measurement on such a word agrees, including every weighted register at every retention. Joint readings from the same site also agree if their entire input fits within that width. The first two masks have identical binary autocorrelation at every lag by reflection.

## From marks to velocities

Inside an individual slot, let s run from 0 to 1, a = 1−|2s−1| and φ(s) = a³(10−15a+6a²). Use the real velocity profile w = G(b_j φ−1/9), with actual initial velocity i w. It is C² since the first two derivatives of the quintic vanish at both ends in a. The mean of φ on a slot is 1/2 and the mean square is 181/462. All three velocities therefore have the same distribution, zero mean and the same energy.

    E(0)/L = (G²/2) [(2/9)(181/462)−(1/9)²].

For a comparison to the first mask define g = w−v and its primitive P(x) = ∫₀ˣ g(y) dy. On block boundaries |P| ≤ GL/(2N) by the floor rule. Inside a block add at most GL/N since |g| ≤ G. The primitive is periodic by mean cancellation, so

    ‖P‖∞ ≤ 3GL/(2N).

This estimate holds for every M. For the third mask compare to v = 0. Its mean cancels in every nine-block period, so ‖P‖∞ ≤ 9GL/N. Its comparison solution is constant. The second mask is the exact reflection of the first since the slot pulse is even about its own center.

## The discrepancy seen by the nonlinear wave

Let U be the smooth comparison solution and u the binary solution. Set α = γ/2, q = exp(αt)(u−U). Then

    q_tt−q_xx = α²q + exp(αt)(f(u)−f(U)) = F,
    q(0) = 0,    q_t(0) = i g.

Fix any finite T. By [138](../138-refine/README.md#smoothness-and-the-reach-of-the-pulses) the smooth waves exist on that interval. While |u−U| ≤ 1, let Λ = α²+1+3(1+max |U|)², using the whole comparison solution on this interval. The real derivative of f on this disk gives |F| ≤ Λ |q|. The free wave from g equals i(P(x+t)−P(x−t))/2. The d'Alembert integral and iteration give

    ‖q(t)‖∞ ≤ ‖P‖∞ + Λ ∫₀ᵗ (t−s) ‖q(s)‖∞ ds
             ≤ ‖P‖∞ cosh(√Λ t).

For the last inequality, each further integral of the constant term contributes (Λt²)ʲ/(2j)!, and the remainder tends to zero by boundedness on the compact interval. For sufficiently large N the right side stays below one. Continuity now closes the assumption and u−U tends uniformly to zero, uniformly in M.

Thus any nonvanishing terminal curve U(T) gives the same winding for u(T) by straight interpolation once N is large. This is a finite-time transfer. It does not imply convergence of the energies, since the initial velocities oscillate strongly.

## Why the extra kinetic energy does not persist

Differentiate the same wave formula. For e = u−U,

    e_t ± e_x = exp(−αt) i g(x±t) + O_T(1/N).

Indeed the two characteristic derivatives of the forced response are integrals of F along the corresponding rays, bounded by TΛ sup |q|. The derivative of exp(−αt) introduces another term bounded by α sup |q|. Using the sum and difference of the two derivatives, the extra quadratic energy is exp(−γt) ∫ g²/2 + O_T(1/N). Cross terms with U_t and U_x are O_T(1/N) by integration by parts against shifted primitives P(x±t), because both comparison derivatives have bounded spatial derivative. The potential difference is also O_T(1/N). Therefore, for each fixed t ≤ T,

    E(u(t)) = E(U(t)) + exp(−γt) ∫ g²/2 + O_T(1/N).

Here ∫ g² = ∫ w²−∫ v² + O(1/N), again by integration by parts using v and P. In particular it stays bounded independently of N and M.

Suppose [156](../156-persist/) succeeds with a strict energy gap below .939. Increase the comparison time to one fixed T after its checkpoint, long enough that the decaying correction uses less than half of the gap. The comparison energy cannot increase and the comparison winding is protected. For sufficiently large N the O_T(1/N) term fits inside the remaining gap. Both the winding and the permanent protection now transfer to u. This uses two successive choices, first T then N. It makes no uniform approximation claim as T tends to infinity.

Consequently each successful smooth example gives, at the indicated time, binary masks with windings −1, +1 and 0 and identical histograms through M+1. The [153](../153-odd/) example gives a finite-time claim at T = 3/2. The [156](../156-persist/) example would also give a permanent claim. Since the choice of N works for every M, fixing any sufficiently large N and increasing M gives a common observation width covering at least the fixed fraction 1/N of each ring. The proof does not estimate the smallest usable N.

## A limited readout using the same site twice

Use N divisible by 36 so n = NM is divisible by four. Write x_j for the binary slot values and μ = 2/9. At site j take two readings

    H_j = (G/2n) Σ_{0≤k<n/2} (x_{j−k}−μ),
    J_j = (G/2n) Σ_{0≤k<n/4} (x_{j−k}−μ).

Predict that the single scalar R = mean H²J separates the three masks, even though mean H³ is always zero. Indeed H_{j+n/2} = −H_j. Reversing the string, shifting the index and using H_j−J_j = J_{j−n/4} turns R into mean H²(H−J) = −R. The symmetric control has H = J = 0 because both widths contain whole periods of nine blocks. Independently shuffling the two readings destroys the split in expectation, since mean J = 0.

For the first mask let θ = 2π(j+1)/n at the right edge of the newest slot. If v = A sin θ + B sin(2θ), the corresponding integrals of v divided by the whole period are

    H* = −(A/π) cos θ,
    J* = [ A(sin θ−cos θ) − B cos(2θ) ] / (2π).

These are close to the registers without any wave simulation. The discrepancy of the cumulative bit integral from the cumulative p integral, both divided by L, stays in [−1/N,0] on the whole ring. On block boundaries this is the floor rule. Inside a block it is monotone, since the bit is fixed at zero or one. Taking a difference of two such cumulative discrepancies proves

    |H−H*|, |J−J*| ≤ G/(2N).

The mean of (H*)²J* on these evenly spaced points equals its integral average since it only uses frequencies through 4 and n ≥ 36. Thus

    R* = −A² B/(8π³).

For the reflected profile, v(−x) = −v(x), so the comparison has opposite sign. This is also the sign of the winding predicted by the smooth certificates. It is a readout for the specified examples only.

Now insert the factor r^k = (1−1/n²)^k in the two sums without changing their normalization. Each sum changes by at most G/(16n), using 1−r^k ≤ k/n². Put

    δ = 9G/(16N),   C = A/3,   D = (3A/2+B)/6.

Then |H*| ≤ C, |J*| ≤ D and the scalar changes from R* by at most (C+δ)²(D+δ)−C²D. For the third mask its magnitude is at most δ³. Check for both parameter choices at N = 2304 that

    (C+δ)²(D+δ)−C²D + δ³ < A²B/(8(22/7)³).

This would give strict separation for every larger N divisible by 36, with or without this small decay. This argument works uniformly for all M, including when M/N is unbounded.

For a different control let the fixed retention be 1/2 with registers normalized as (1−r) times the weighted sum of centered bits. This keeps their magnitudes at most one. Truncate both readings after M+1 terms. The truncated mixed cubic means coincide by the common word histograms. Each tail is bounded by 2^(−M−1), so the absolute difference of the mixed means between any two masks is at most 6 × 2^(−M−1). This claims a bound on a particular statistic. It does not claim equality at infinite precision or rule out every other readout.

If the smooth outcomes are certified, choose N large enough for both the readout and the corresponding winding transfer. Increasing M at fixed N then drives this fixed-retention split to zero while preserving a winding difference of two. Changing M alone at arbitrary small N has no guarantee of achieving the smooth winding.

## Checks and failure conditions

1. For both smooth applications use N = 72,144,288,576,1152,2304 and M = 1,2,4,8. Generate the block words from the integrated p above. Store one block string per case and N. Compute analytical integrals at the edges using ordinary arithmetic in one implementation and high precision in the other. Check floor agreement, count, no touching, period, half and quarter windows, reflection and the equality of length M+1 word histograms exactly on the resulting bits. Compare the block primitive discrepancies with the displayed bounds. Check the slot area, mean square, and the inequalities for R with rational arithmetic.
2. Compute R from the integer box sums and the fixed-half mixed cubic exactly. Use the analytic bound for the slowly decaying registers. Predict R < 0 on the forward masks already for N ≥ 144 in this sample. Verify the reflection identities, zero half-window cubics and the fixed-retention bound. Report any earlier failures. No claim of a universal sign rule outside these families.
3. On N = 72,144,288,576 and M = 1,2, sample the forward, reflected, symmetric and smooth harmonic launches at eight equally spaced midpoints per slot. Use the centered [138](../138-refine/) update with old layer 1−d(1+γd/2)u_t(0). Use h = L/(8NM), T = 3/2 for the first case and 24 for the second. Take d = T/ceil(2T/h). Record winding, minimum chord, maximum displacement from the corresponding numerical smooth field and physical energy from the centered velocity, adjacent gradients and nodal potential. The control for the symmetric launch is constant. Compare the energy to that of its smooth comparison at T plus exp(−γT) times the initial energy difference on this grid.
4. On these finite grids predict winding −1 on the smooth harmonic at T. For the binary launches at the largest dynamical N = 576 predict −1,+1,0 in forward, reflected and symmetric order. Require reflection and the sign reversal of defined winding on every tested grid. At 576 expect the maximum field discrepancy to be smaller than at 72 at the same M. Predict relative energy discrepancy below 20 percent against the formula for both forward cases at 576, both M values. Take the predicted energy as denominator. For the second case at 576 forecast binary terminal energies below .939. A failed test challenges the practical grid forecast. A grid value below the barrier does not prove the continuum inequality. Increasing N at fixed samples per slot changes the input at the mesh scale. The continuum argument above does not interchange that limit with numerical convergence.

Save `masks.csv`, `estimates.csv` for the register tests, and `trials.csv` for the grid results. Keep all misses. Use a separate replay of the finite trajectories. The conclusion about all sufficiently large N relies on the proof and a successful smooth certificate, independently of these grid comparisons.
