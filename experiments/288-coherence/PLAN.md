# 288 · How much coherence does a turn need?

Use the angular dipole model of [285](../285-cascade/). Keep the pure spinless d input, distinguish the two photon lines and choose an oriented great circle avoiding zeros of the wave. Let an unobserved record partially distinguish the three intermediate p paths in a **fixed** circular basis about the laboratory z axis.

We predict two different thresholds.

* If we keep just the two analyzer settings of 285, pointing at one tilted target, **any loss of coherence can defeat the guarantee** on conditional data. This can happen even with exactly known noise.
* With a larger finite set of joint angular data and the same target, even **arbitrarily weak positive coherence** can suffice. Its amount need not be known. We derive the criterion, including complete zeros, unequal losses and an exception for unknown phases.

This is a model of one cascade on identical copies, with exact statistics. We do not estimate rates, line shapes or feasible experimental precision.

## How to lose information

Write H for the unitary frame with columns

    h₊=(1,i,0)/√2,     h₋=(1,−i,0)/√2,     h₀=e_z.

As in 285 use f(r)=rᵀ A r with A symmetric and trace free, L=tr(AA†)>0. Define

    B=H† A conj(H)/√L.

Its columns u₊,u₋,u₀ are the normalized first-photon coefficients for the respective second-photon paths. Conversely A/√L=H B Hᵀ. Accordingly

    B=Bᵀ,     2B₊₋+B₀₀=0,     tr(BB†)=1.

Suppose path j leaves an unobserved unit vector e_j in an auxiliary space. Form the joint amplitude Σ_j u_j ⊗ h_j ⊗ e_j, using H coordinates on the first arm. Squaring and summing over an orthonormal basis of the auxiliary space gives the two-photon density in blocks, with the second index labelling blocks,

    D_jk=C_jk u_j u_k†,      C_jk=e_k† e_j.

Here C is Hermitian positive semidefinite with diagonal ones. Conversely any such matrix works. Factor it as a matrix times its adjoint by diagonalization and take its rows as the component lists of e_j. The coupling h_j↦h_j⊗e_j preserves inner products by orthogonality of the h_j. This explains physical admissibility within the model. Independent choices of three arbitrary factors inside the unit disk need not work.

One example sets every off-diagonal entry to ε∈[0,1]. With probability ε leave the paths coherent, and otherwise record j in orthogonal states. Another example is a random precession angle t, giving path j the factor exp(i m_j t) for m₊=1,m₋=−1,m₀=0. Then

    C₊₀=C₀₋=α=E exp(it),     C₊₋=β=E exp(2it).

This is an average of admissible rank-one matrices. [Quantum beats in continuously excited atomic cascades](https://pro.college-de-france.fr/jean.dalibard/publi3/Optcom_84.pdf#page=2) reports time-dependent correlations in a calcium cascade with a different upper angular momentum. We use a prescribed phase law on the intermediate levels, without attributing our exact model or any orbital winding measurement to that experiment.

## How much of D can we observe?

Single directions carry two transverse polarizations. Project D onto a Cartesian transverse plane on each arm, using the corresponding complex change of basis first. In a fixed pair of planes, use three analyzer bases per arm. In each plane use its two real Cartesian axes, their two diagonals and their circular combinations. Take all nine pairs of analyzer settings and the four labelled outcomes each.

The four real Hermitian coordinates on a plane are obtained from the total and the three differences. Indeed the projectors sum to I in each basis. Their differences are the two by two matrices with diagonal (1,−1), with off-diagonal entries 1, and with off-diagonal entries −i,i respectively, all other entries zero.
 Products of the four matrices including I give sixteen mutually orthogonal matrices in the trace inner product. Sums, differences and correlations of the joint counts give all sixteen coefficients, determining the projected block.

Use all three Cartesian propagation directions per arm, giving 81 settings. Every two product coordinates (i,j),(k,l) in Cartesian components occur together in some pair of transverse planes. One simply needs to include i,k on one side and j,l on the other. This gives the entire D in calibrated units of 285. There is no minimality claim.

What if each directional pair gives **only conditional probabilities**, with a dark pair recognized? Each nonzero block is now known up to its positive trace. A dark block is zero by positivity. Pick a nonzero diagonal entry in any block. Its ratio with every other diagonal entry follows by the same common-plane rule. D has trace one so all nine diagonal entries are determined. Sum the appropriate four in each block to fix its trace. This proves the result again without absolute angular rates.

## A sharp criterion using that information

For this section assume every nonzero C_jk has known phase. This includes nonnegative real entries of unknown size. The locations of zeros need not be supplied. An active path means u_j≠0, testable from D_jj. That block fixes the column up to phase. For two active paths a visible D_jk≠0 fixes their relative phase by the known phase of C_jk, and

    |C_jk| = ||D_jk||_F / √(tr D_jj tr D_kk).

The symmetry and trace requirements on B give other relative phases. Whenever B_jk≠0, symmetry equates the two entries and joins these columns. Whenever B₀₀≠0, both outside columns join through B₊₋≠0, and the trace joins them to the central column. These are phase equations on nonzero complex numbers. They also give a direct algorithm by following edges from a chosen reference column.

We predict that **every input ray is identified exactly if and only if C₊₋≠0**. To see sufficiency, first join both active outside columns, if there are two. An active central column always joins an outside one through either symmetry or the trace constraint. At least one outside column is active by the trace constraint.
 Conversely when C₊₋=0 take B diagonal with two nonzero outside entries. Their relative phase disappears from D.

For deciding **W alone** on a prescribed regular circle, let n be the unit normal. Predict the following.

| Target | Necessary and sufficient channel condition for all such inputs |
|---|---|
| n_z²=1 | None |
| n_z=0 | None |
| 0<n_z²<1 | C₊₋≠0 or both C₊₀ and C₋₀ nonzero |

* At the pole, 285's second circular analyzer singles out one path. The coherent test remains valid, directly from the diagonal blocks.
* At n_z=0 the circle passes through z, so regularity requires B₀₀≠0. This joins all three columns.
* If both outside-to-center factors are present, any active center joins both active outside columns. An absent center implies B₊₋=0. Then the field is a sum of the two terms b₊(x+i y)² and b₋(x−i y)² alone. For n_z≠0 the projection onto x,y has orientation sign n_z. The real-linear map w↦b₊w+b₋conj w has determinant |b₊|²−|b₋|². Equality of lengths yields a node since the squared projected argument covers the full circle. Otherwise

      W=2 sign(n_z) sign(|b₊|²−|b₋|²),

  using only the measured lengths. This is the exception where the state can be ambiguous while the target answer is fixed.
* For necessity at an oblique target rotate around z to write the plane as z=κx for κ≠0. If C₊₋=C₊₀=0 take

      f=(x+i y)²+q z(x−i y),     q=±√2/κ.

  The + column is isolated and the other two change sign together. Thus the full D agrees. The circle traces after setting z=κx are exactly those of 285 in the (x,y) coordinates. One turns twice in magnitude, the other zero.
  Complex conjugation of the input exchanges the two outside roles, covering C₊₋=C₋₀=0 without requiring the channel itself to be conjugation symmetric.

### Unknown phase law

For the random precession model, even if α,β are wholly unknown, a nonzero α suffices for all regular W decisions. Indeed when the center is active it joins at least one outside column by a nonzero equality in B. This fixes that relative phase independently of C. Its off-diagonal block then gives α, conjugating as needed. The preceding argument now applies. If the center is absent the special two-term rule applies directly. To see why this does not guarantee full state recovery, use the diagonal example at α≠0, β=0 obtained with t equally likely ±π/4.

If α=0, an unknown phase of β can matter even at |β|=1. Use the q pair on an oblique target. For one state take t equally likely 0 and π. For the other use π/2 and 3π/2. These give β=1 and −1. The sign change exactly compensates the changed two-column product, so even full D agrees. This compares different channel explanations. With either channel fixed and known, the input alone is identifiable.

Adding a known precession angle to every hidden angle only multiplies D_jk by a known phase. It cannot recover a missing block or break equal D under the same added angle. **Recording a delay** is different. For t uniform on a whole cycle, discarding t gives α=β=0. Keeping only one known half-cycle [0,π] gives α=2i/π, β=0. W is then guaranteed. Keeping [0,π/2] gives β=2i/π and guarantees the state. This uses selection independent of path with nonzero retained mass. A fully dephased record with no access to its cause need not permit any such selection.

## Can we just keep using two settings?

Use the same uniform off-diagonal factor ε defined above. Keep the tilted target of 285, X=(1,0,1)/√2, Y=e_y, n=(−1,0,1)/√2. Both photons travel along n. Use the two real settings on the first arm, circular on the second, exactly as in 285. We first exhibit a failure of the **readings themselves**, then a separate failure of using a coherent formula on noisy data.

Take the following symmetric trace-free A expressed in the X,Y,n frame with all five variables real,

    [ x    i z     p    ]
    [ i z   y     i r   ]
    [ p    i r    −x−y  ].

The wave on the circle is x cos²θ+y sin²θ+i z sin(2θ). For x,y,z nonzero it winds twice in magnitude iff xy<0. The sign in that case is sign(xz). Define T_X,D_X as the sum and difference of circular readings given the real analyzer label X, before dividing by L. Define T_Y,D_Y similarly. The full two settings reduce to these four numbers. For diagonal real inputs the two readings are averages of the X and Y readings because the X amplitudes are real and the Y amplitudes imaginary, in both the coherent sum and each separated path with the circular analyzer.

In the coherent part the X sum and difference are x²+z² and 2xz. In the fully separated part, the three first amplitudes on X are (x−p±√2 z)/2 and (x+p)/√2. The three paths have second-arm circular sums 3/4,3/4,1/2 and differences 1/√2,−1/√2,0. Thus

    T_X=ε(x²+z²)+(1−ε)[3(x−p)²/8+3z²/4+(x+p)²/4],
    D_X=z[(1+ε)x−(1−ε)p].

For Y replace (x,z,p) by (z,y,r) and negate the difference.

For any 0≤ε<1 put K=(1+ε)/(1−ε), p=Kx, r=Kz. Both differences vanish. Set x=±1,y=z=1. The raw sums stay unchanged, so conditioning on this direction pair gives identical data. The windings differ. The norms L can differ here. This ambiguity holds even if ε is given.

To include absolute units at ε=1/2, K=3, the sums reduce to

    T_X=(13/4)x²+(7/8)z²,     T_Y=(13/4)z²+(7/8)y²,
    L/2=10(x²+z²)+y²+xy.

Take h=26/7, d=10(1−1/h)−h=327/91 and u=(d+1)/2>1. Use

    first    x=√(u/h),          y=√(u h),      z=1,
    second   x=−√((u−1)/h),     y=√((u−1)h),  z=√2.

Both sums agree. The change in L/2 is d−(2u−1)=0. The first state gives W=0 and the second W=−2. Full angular data still distinguish them.

### A different threshold for a particular state

Return to the two waves f_q in 285 with q=±√2 at κ=1. At full dephasing the two differences before dividing by L=6 are the same for both,

    D_X=1/(2√2),     D_Y=√2.

The coherent values are (1/2,√2−1) for positive q and (−1/2,√2+1) for negative q. The diagonal labels give their average in each case. Hence for negative q the **uncorrected** signed-current test of 285 would declare +2 when ε<√2−1 even though the answer is zero. At equality its margin vanishes. This threshold for that test differs from the sharp distinction above for all states.

### Weak coherence is a small signal

For those two states the difference of their full density matrices has Frobenius norm 4ε/3. In the H coordinates, only the +,− and +,0 blocks and their adjoints differ, each of norm 2ε/3. In the units of 285 a single product power differs by at most 4ε/3 by the trace inner product with a rank-one projector. The sum T over a pair of directions differs by at most twice that, using the rank-four projector.

In this example T≥1/6 at every direction pair. Indeed ε is also produced by choosing t=0 with probability ε and otherwise a uniform angle. Each fixed t multiplies the pure tensor by a unitary on the second index, preserving the least singular value 1/√6. In a two-dimensional incoming transverse space some unit vector is mapped into the outgoing transverse space by dimension. Hence the squared projected matrix norm is at least 1/6. Averaging preserves the bound. Thus any single labelled conditional probability can differ by at most

    (|ΔQ|+|ΔT|)/min(T,T′) ≤ 24ε.

Conversely look at the particular partner-conditioned fraction in 285. With first direction z and second X, sum over the second polarization. Its total T is 7/12 for each of the coherent and dephased components. The dephased fraction on first label x is 1/2 for both states. Thus the observable fraction is

    1/2−ε q/7.

The two possibilities are distinguishable from this one number with error strictly less than ε√2/7. Equality admits the common midpoint. This statement assumes one of the two known waves. The full data only guarantee uniform separation of this pair proportional to ε. They imply no uniform noise guarantee as ε tends to zero.

## Exact checks and rejection

No scoring pilot. The calibrated pair at ε=1/2 came from solving the equal-norm constraint, and the threshold √2−1 from the two known q states. Use two independent standard-library calculations, no staged input. Save `cases.csv` and `controls.csv`. Treat equality and strict decisions exactly.

1. Use each of the following six waves. Use ε=0,1/4,1 and the precession with equally likely angles ±π/4. Check all 81 settings, recovery of D by common-plane observations, agreement after conditioning and the count of dark plane pairs. Verify transversality. Require at least one dark pair somewhere in these cases.

       (x±i y)²
       (x+i y)² ± √2 z(x−i y)
       x²−y²
       x²+y²−2z²

2. Test every pattern of the three visible edges. Use C_jk=1/4 for present edges, real and symmetric, zero for absent edges. These matrices are positive definite by strict diagonal dominance. Reject one impossible choice with C₊₀=C₀₋=1, C₊₋=0. For B before normalization take each of B₊₊,B₋₋,B₊₀,B₋₀,B₊₋ independently in {0,±1,±i}, excluding the all-zero tuple. For all these states test phase connectivity where claimed and enforce the diagonal exception. Compare with direct enumeration of the undetectable column changes by factors ±1. Equality of each required phase is a graph constraint, so changing one disconnected component by −1 detects any lost relative phase. Retain the counts for each pattern and active support. Test the unknown α argument by requiring identification of at least one adjacent factor whenever the central column is present and α≠0.
3. At κ=1,1/8,8 and −1 check the oblique counterexamples and their conjugates, all claimed equal blocks under each applicable pattern in test 2 and the two different random delay explanations. Verify the discrete precession factors and that adding π/4 to the precession preserves the ambiguity. Check the half-cycle and quarter-cycle integrals after multiplying by π. For a diagonal exception with outside magnitudes 2,1 and 1,2, vary the second phase over fourth roots of unity. Check W using the indicated orientation (increasing y from positive x) and the rule at these four slopes. Require a node at equal lengths.
4. For ε=0,2⁻²⁰,2⁻⁸⁰,1/4,√2−1,1/2,1−2⁻²⁰,1 test the q pair, its coherent decision rule, the full difference norm and partner fraction. Check the margin threshold at equality. Require the full angular difference and the partner difference nonzero even at the least positive value. For each ε<1 check the conditional ambiguity of the two-setting example, requiring unequal absolute powers. At 1/2 test the additional calibrated pair. Verify W from the angular fields. Test both the coherent formula and the actual dephased sums by direct projection on each path.
5. As exceptional controls take (x+i y)², x²+y²−2z² about the pole, and y²+z²−2x² about the x axis. Check the regular answers +2,0,0 at ε=0. Verify an absent central path (u₀=0) forces a zero at z on a circle through z. Include the diagonal two-term example above on that circle.

Retain misses. A failure of the pure-state symmetry or support cases withdraws the corresponding phase recovery. An obstruction using only conditional units cannot give an absolute obstruction. A wrong threshold for the single example need not affect other measurements. No two settings are claimed optimal at partial visibility, and no finite-shot claim follows from identifiability alone.
