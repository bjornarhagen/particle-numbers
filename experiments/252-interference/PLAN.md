# 252 · How far apart must two samples be allowed to interfere?

[247](../247-phaseviews/) allowed a separate phase reference on each great circle. Can we remove direct phase readings altogether? Compare two ideal instruments on a circle. One measures intensity and combines pairs of points before measuring again. The other reads intensity and a directed tangential current. Use the same [141 shell model](../141-atoms/PLAN.md#physical-inputs), including a known radius with every radial factor nonzero, and the conventions of 247. There was no numerical pilot. The earlier visibility, geometry and single-mode interference results informed these tests.

## One trace and two instruments

Let f be a complex trigonometric polynomial of degree at most d=n−1≥1, written in the known oriented angle θ on a circle. The target is f up to a constant phase. Take M≥1 samples at θ_j=2πj/M. All measurements refer to identical preparations.

* **Pair interference.** Read I_j=|f_j|². Choose a positive integer L. For all pairs of different sites with cyclic distance at most L read |f_j+f_k|² and |f_j+i f_k|² with the order known. Predict a sharp minimum

      M = max(2d+1, 4d−2L+1).

  In particular immediate neighbors suffice at 4d−1 points. At L≥d the minimum falls to 2d+1.
* **Directed current.** Read |f|² and J=Im(conj(f) f′) at each site. This is the angular derivative convention of [204](../204-current/), applied to a static trace. Predict a sharp minimum of **4d+1** equally spaced sites. We treat exact current as a supplied observation.

These are requirements for one arbitrary trace. They give sufficient sample numbers per circle for the whole shell with the placement in 247. The whole shell shares information between views. A lower bound on one trace need not be necessary on every circle of a joint design.

## A disconnected graph can still determine the trace

The two interference readings minus I_j+I_k are twice the real part and minus twice the imaginary part of conj(f_j) f_k. If f and g agree on all the data, their sampled zeros coincide. On each connected component of the graph linking nonzero sites at distance at most L, the ratios g_j/f_j are a single unit number.

At M≥2d+1 a zero list implies the zero polynomial. If the graph is connected, alignment of one phase suffices by interpolation, including the known zeros. Otherwise there are at least two disjoint gaps in cyclic order with at least L consecutive zero sites each. Indeed if at most one gap between successive nonzero sites prevented a link, all the others would give a connected path.

Set h=2π/M and consider

    W(θ) = f(θ)g(θ+h) − g(θ)f(θ+h).

The extreme frequencies ±2d cancel, so the degree is at most 2d−1. Every sample is a zero since neighboring nonzero ratios agree and corresponding zeros are shared. When both sites j and j+1 vanish, differentiation gives W′(θ_j)=0 too. The two gaps therefore give at least M+2(L−1) zeros counted with multiplicity. At the predicted threshold this is at least 4d−1. Multiplication by exp(i(2d−1)θ) turns W into a polynomial in exp(iθ) of degree at most 4d−2. The derivative of exp(iθ) never vanishes, so multiplicities are preserved. Hence W vanishes identically.

Choose a shifted M-point grid avoiding the finitely many zeros of f. The identity for W forces all its ratios to agree. Since M>2d this implies g is a constant multiple of f everywhere. At an original nonzero sample that constant has modulus one. This proves sufficiency even when a direct attempt to transfer phases over nonzero samples would stop at a gap.

### Ambiguities below the threshold

Take real trigonometric polynomials P,Q and f=P+iQ, g=P−iQ. At M≤2d choose a nonconstant P vanishing at every site and Q=1. To prescribe 2d zeros, including repetitions if needed, take the product of sin((θ−α)/2) over those angles α. Expanding each sine in the two half-angle exponentials shows that the product has integer frequencies between −d and d and is nonzero off the prescribed set.

At 2d<M≤4d−2L put two runs of length a=M−2d on the cyclic grid separated by gaps of lengths L and 4d−M−L, both at least L. Use the products above to make P vanish off the first run and Q vanish off the second. Each complement has exactly 2d sites. The two ratios g/f are +1 and −1 on the runs. No allowed pair links them. All measurements agree with no common aligning phase.

The states can be realized on a chosen great circle in the shell. For instance extend cos(mθ), sin(mθ) from the equator by the real and imaginary parts of (x+i y)ᵐ. This extends P,Q to real spherical polynomials through degree d. As in 247 their two complex combinations have conjugate shell coefficients after dividing by the real radial factors, hence equal norm. Common normalization preserves the ambiguity.

## What current adds

I=|f|² has degree at most 2d. In J the factor on each pair of frequencies m,k is (m+k)/2, so the frequencies ±2d vanish. Any 4d+1 distinct samples suffice to interpolate both functions. If I is nonzero somewhere, on an open arc containing such a point we have

    f′/f=(I′/2+iJ)/I.

Two indistinguishable traces therefore differ by one phase on that arc. The polynomial zero count extends that relation across the whole circle, including any isolated zeros.

For M≤4d equally spaced samples there are at most 2d−1 distinct angles strictly between 0 and π. Divide those angles into A,B with at most d and d−1 elements respectively. Let

    P=∏_{a in A}(cos θ−cos a),
    Q=sin θ ∏_{b in B}(cos θ−cos b).

The nonzero polynomials P,Q have opposite reflection parity and P Q vanishes at every sampled angle, including the reflected ones. Thus the two real traces P±Q agree in intensity at each site and have zero current everywhere. Using x,y for cos θ,sin θ gives real polynomial extensions even and odd under reflection in y. Their shell amplitudes are orthogonal, since reflection preserves the angular inner product separately in each degree and the known radial scaling depends only on degree. This also permits common normalization.

These examples test both interference readings. Keeping only the quarter-turn combinations fails on the last real pair, since the imaginary products are zero. Keeping only in-phase combinations loses the distinction between any field and its conjugate. At M=4d, even adding current to the quarter-turn data leaves the real pair ambiguous.

## What follows for the whole shell?

For either instrument the per-circle threshold and 2d+1 planes in general position give recovery up to a common phase by 247. The **number of planes** stays sharp, since proportional traces up to phase agree on both instruments, even for current with its tangential derivative. All meridians together and the six-plane example in 247 remain insufficient at their respective shell numbers.

For current there is a matching global obstruction when the guarantee is required for arbitrary placements of the samples. Fix any finite set of measured planes. Choose the x axis neither contained in nor perpendicular to any of them. Take 2d auxiliary planes, one x=0 and the rest with distinct normals in the yz plane. All but the first intersect one another in the x axis. Choose their intersections with x=0 to avoid the finitely many lines where measured planes meet x=0. Thus each measured circle has 4d distinct intersections with the auxiliary planes. Let P be the product of the first d auxiliary equations and Q the product of the rest. These have opposite parity in x, so again P±Q have equal physical norms. At those 4d samples on each measured circle they agree in intensity and have zero current. These sample positions need not be equally spaced. For pair interference we make no sharp claim about joint designs trading more circles for fewer samples on each.

### Stability at fixed dimension

For the sufficient designs with finitely many readings, all measurements are real linear functions of the Hermitian matrix aaᴴ of the complex field coefficients a, including the derivative products. Write the resulting linear map as M₀. Use the Euclidean reading norm and Frobenius matrix norm. On Hermitian matrices H of Frobenius norm one, rank at most two and trace zero, the minimum of ‖M₀(H)‖ exists by compactness. It is strictly positive. Otherwise H has eigenvalues ±1/√2 on two orthogonal unit vectors, whose identical measurements contradict recovery. Call this minimum m.

For normalized shell vectors a,b, the squared phase-aligned distance is 2−2|aᴴb|, bounded by 2−2|aᴴb|²=‖aaᴴ−bbᴴ‖². Thus the phase-aligned distance is at most the reading difference divided by m. This uses the rank-two argument in addition to injectivity. The same proof works on unit Fourier coefficient vectors of a single trace. No positive constant uniform over dimensions or nearly degenerate placements is asserted. Allowing traces to shrink all the way to zero would rule out such a Lipschitz bound by quadratic scaling.

## Exact tests and rejection

1. For each d=1,…,4 and L=1,…,d+1 let T be the predicted interference threshold. At M=T−1 and T enumerate every nonempty subset of sites with at most 2d absent. Each such support can occur by putting the missing angles among 2d prescribed roots and any remaining roots off the grid. Count disconnected supports and those where M plus the number of consecutive pairs of absent sites exceeds 4d−2. At T require that every disconnected support passes this multiplicity test. At T−1 with L<d require an inconclusive disconnected support. These are counts of support patterns, without a probability distribution on waves.
2. Challenge the rule that graph connectivity is necessary. With L=1 at T predict that more than 95% of the counted supports are disconnected at d=3 and d=4. At d=2,L=1,M=7 try zeros exactly at j=0,2. Expect two components despite unique recovery. Record counts in `thresholds.csv`.
3. For d=1,…,8 and L=1,…,d+1 check the ambiguity construction at every 1≤M<T, including all permitted cyclic pair products. Use integer root and support sets. At M≤2d take all sampled angles as roots, repeating the first to complete 2d. Above 2d take the two runs in order starting at j=0 with first gap L. Check that length L+1 reaches across the shorter gap. Test the current counterexample separately at every M through 4d, assigning up to d interior angles to A first, then the remainder to B. Verify sine and cosine root coincidences by their exact index symmetries and include the quarter-turn-only failure. For global current use measured normals (1,j,j²) for j=1,…,2d+1 and auxiliary planes x=0 and y=r z for r=1,…,2d−1. Check all 4d sample positions distinct on every measured circle. Save the witness outcomes in `witnesses.csv`.
4. For d=1,…,8 use test traces with coefficients f_m=m+d+1, g_m=1 on −d through d. Verify the cancellation at both extreme frequencies of W as a polynomial in exp(i h), and of J for f. Predict the next coefficients are nonzero for both and that I for f retains both extreme terms. Test the interference identities using complex integers with both coordinates from −2 through 2. Require that the two readings distinguish all possible products for fixed single intensities. Try dropping each reading and expect collisions. Record the controls in `controls.csv`.

Use two independent exact implementations. Failure of the multiplicity argument or either construction withdraws the corresponding sharp threshold. Keep any failed count predictions. The finite tests check the algebra and edge cases. They cannot supply the uniform stability constant or rule out better joint designs.
