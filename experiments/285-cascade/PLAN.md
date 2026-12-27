# 285 · Can a pair of photons reveal a turn?

In an ideal spinless electric-dipole cascade, predict that **all single-photon probabilities can agree for two initial d states with different winding magnitudes on one circle**. In the coherent model two fixed joint polarization settings should determine even the signed winding. One setting should fail even for the magnitude. We specify the direction geometry for that last comparison.

The [NIST E1 table](https://physics.nist.gov/Pubs/AtSpec/node17.html) gives the parity and one-electron angular rules. [Chluba and Sunyaev, §3.2](https://www.aanda.org/articles/aa/pdf/2008/12/aa7921-07.pdf#page=5) identify the 2p intermediate level in the hydrogen 3d to 1s cascade and discuss interference with nonresonant terms in the full spectrum. We keep only 3d → 2p → 1s, distinguish the two photons by their lines, and use a degenerate, coherent 2p subspace. Ignore spin, recoil, external fields, other multipoles, competing paths and frequency dependence of the angular factors. Assume identical independent preparations of one pure state. There is no inference about actual atoms, rates, time profiles or trajectories.

## The angular model

Write the angular wave as f(r)=rᵀ A r on the unit sphere, with A a symmetric complex 3 by 3 tensor of trace zero. Put L=tr(AA†)>0. Use the oriented circle in the span of real orthonormal vectors X,Y with normal n=X×Y. Assume f has no zero on the circle. As in [254](../254-octupole/), W counts phase turns as r=X cos θ+Y sin θ goes once around. No amplitude normalization affects W.

For the two propagation directions k,l and unit complex analyzer vectors u,v require kᵀu=lᵀv=0. Use the emission convention with conjugated polarizations. The dimensionless joint reading is

    Q(u,v) = |u† A conj(v)|²/L.

To derive it, use any orthonormal complex frame h_j for the three p states, whose angular waves are √3 h_jᵀr in sphere mean normalization. The s wave is 1. Multiply f by √(15/(2L)) for the d wave. The second moment of r is I/3 and the fourth is

    E r_i r_j r_a r_b = (δij δab + δia δjb + δib δja)/15.

Indeed by rotations the fourth moment along a vector is proportional to the fourth power of its length. A unit component has fourth moment 1/5 by uniform area in height. Comparing coefficients gives the identity. With dipole factors u†r and v†r the angular integrals give

    d → p_j       √(2/(5L)) u† A conj(h_j),
    p_j → s       v† h_j /√3.

Nonzero radial factors are common across the p sublevels. Summing the products before squaring yields Q up to the common factor 2/15 and the squared radial factors. With P_k=I−kkᵀ the sum of the two analyzer projectors at k equals P_k. Its solid-angle integral is (8π/3)I. Thus the normalized joint density per unit solid angle on both arms is (3/(8π))²Q, with Q in units used below. We condition on this cascade occurring. The total over polarizations at k,l in those units is

    T(k,l) = ||P_k A P_l||²_F/L,

with the squared Frobenius norm summing squared entry magnitudes. Conditional probabilities **given both directions** are Q/T if T>0.

## What is lost in one photon

Integrate over the partner direction and sum its polarizations. The single-photon angular density on the first arm is (3/(8π))u† AA† u/L. By symmetry the second arm has the same formula with v. Even the full angular coherence kernel on the first arm, comparing two different modes, uses only u† AA† u′/L and the same constant in this model.

Test two families.

1. Every rotation and conjugation of the cyclic wave x²+ω y²+ω² z², ω=(−1+i√3)/2, has AA†/L=I/3. With normal (1,1,1) the displayed wave winds −2 times, its conjugate +2. Rotating the wave around z with cosine 3/5 and sine 4/5 changes the magnitude to zero by the [triangle criterion](../254-octupole/).
2. In fixed Cartesian coordinates set

       f_q=(x+i y)²+q z(x−i y),     q=±√2.

   In the p basis h₊=(1,i,0)/√2, h₋=conj(h₊), h₀=e_z the three columns A conj(h_j) are 2h₊, q h₀/√2, q h₋/√2. This gives identical AA† with L=6. Take X=(1,0,1)/√2, Y=e_y, n=(−1,0,1)/√2. On x=z=1, y=t the real part is 1+q−t² and imaginary part (2−q)t. At X the real value is (1+q)/2, at Y it is −1. The imaginary coefficient of sin(2θ) is positive. The windings are +2 at positive q and 0 at negative q.

Fixing the partner direction already changes this comparison. At k=e_z, l=X, sum the partner polarizations only. The fraction on u=e_x **given k,l** should equal 1/2−q/7 since the numerator before division by L is 7/4−q/2 and the total is 7/2. This is a joint observation even if the second analyzer label is discarded.

### Losing coherence in the middle

For complete dephasing in a **specified** p basis replace Q by

    Qinc(u,v) = Σ_j |u† A conj(h_j)|² |v† h_j|²/L.

For the q pair in the stated h basis even **every joint reading** now agrees, since each column changes only by a phase. In contrast, when the p basis is circular around the target normal, selecting the second photon in a matching basis vector singles out one term. Those coincidences are unchanged by the loss of coherence. The basis relative to the target matters.

## Two settings for the signed answer

Take k=l=n. Both arms have the transverse plane of interest. Write M for A on X,Y and use the real vectors w(θ)=X cos θ+Y sin θ, with circular vectors E±=(X±iY)/√2. A setting measures both outcomes of one orthonormal basis in each arm, giving four labelled probabilities. Use the real pair w(θ),w(θ+π/2) on the **first** arm, and E+,E− on the second. Use θ=0 and π/4 in two settings. With [u,v]=Im(conj(u)v) for complex scalars, put

    a=(M11+M22)/2,    b=(M11−M22)/2,    c=M12,
    f(w(θ))=a+b cos(2θ)+c sin(2θ).

Take the two circular labels in order, defining

    D(θ) = Q(w(θ),E+)−Q(w(θ),E−)
         = 2[(Mw)₁,(Mw)₂]/L = Im(conj(f) ∂θ f)/L
         = A₀+B cos(2θ)+C sin(2θ),
    (A₀,B,C) = 2([b,c],[a,c],−[a,b])/L.

The current identity follows by resolving Mw along w and w′, since ∂θ f=2 w′ᵀ M w. Each pair of orthogonal real labels gives A₀ by averaging their differences. Half their difference gives B at zero and C at π/4. Either use Q in calibrated units or use conditional probabilities. In the latter case every coefficient is divided by the same positive T(n,n)=||M||²_F/L, which does not depend on the analyzers.

When [b,c]≠0 the ellipse encloses zero exactly if the preimage of −a under (u,v)↦bu+cv lies inside the unit disk. Solving the two real equations gives

    |W|=2   iff   |A₀| > √(B²+C²),       W=2 sign A₀ in this case.

Otherwise W=0 under the zero-free promise. A degenerate ellipse is a segment or a point and also has zero winding if regular. A zero margin does not by itself identify a node. These readings also work for complete dephasing aligned to E+,E−,n. Interchanging the two analyzers is justified by symmetry in the coherent model only.

### A finite angular margin

Allow a cone around n on each arm of half angle at most α. For each ray rotate its analyzers by the shortest real rotation carrying n to that ray. Average with a common normalized nonnegative angular weight over the two cones, independent of the two settings and outcomes. A unit vector changes by at most 2 sin(α/2)≤α. In coherent Q each complex amplitude divided by √L has magnitude ≤1, and changes by at most 2α since the operator norm is bounded by the Frobenius norm. Thus a squared reading changes by ≤4α and a difference by ≤8α. This survives averaging. The three recovered coefficients each change by ≤8α and the margin by at most 8α(1+√2).

Hence a strictly larger absolute margin preserves the answer, including sign when nonzero. Conditioning on collection divides all averages by a common positive scale if the collected total is nonzero. The margin bound uses the **unconditioned** Q scale. We assume calibrated settings with the same collection geometry. No exact recovery for arbitrary apertures, lower count rate or finite-shot bound follows.

## Can one setting suffice?

Keep both directions n. Allow arbitrary independent orthonormal bases in the two arms. We predict failure for **each** fixed choice. In the examples below both states have the same ||M||²_F and the same four joint powers. Complete the 3 by 3 tensor with A₃₃=−tr M. Choose the invisible A₁₃=A₃₁ to equalize L, taking A₂₃=0. Explicitly if the two current squared norms are L₁≤L₂, take |A₁₃|²=(L₂−L₁)/2 in the first state. Thus equality holds in absolute and conditional units, without promising equality of full single-photon data in this part.

* If either analyzer basis is elliptic and neither linear nor circular, use it in the first arm by symmetry. Up to phases and real frame choice its columns are u=(c,i s), v=(i s,c), c>s>0, c²+s²=1. Indeed choose the phase of u making its real and imaginary parts perpendicular with the real one longer, by making uᵀu real positive. The second column is then fixed up to phase. A reflection of the frame may reverse all winding signs. Set r=(1+s/c)/2 and

      M = uuᵀ−r² exp(2iψ) vvᵀ.

  On projecting the first arm onto u or v the other term vanishes, hiding ψ for every second basis. The two linear factors of the angular wave have orientation determinants

      cs(1−r²) ± r(c²−s²) sin ψ.

  At ψ=0 both are positive. At ψ=π/2 they are opposite because r>s/c. Each linear factor winds once with its determinant sign, hence the two magnitudes are 2 and 0.
* Both bases linear. In the first basis take M₁₁=i, M₁₂=1 and M₂₂=±i. Any real second analyzer sees identical squares in each row. The waves i+sin(2θ) and i cos(2θ)+sin(2θ) give 0 and −2.
* Linear and circular. Use the linear frame and M₁₁=2+i, M₁₂=1, M₂₂=±2−i. Each row gives a squared norm and an imaginary product unchanged by the choice. The two waves are 2+i cos(2θ)+sin(2θ) and (2+i) cos(2θ)+sin(2θ), again giving 0 and −2.
* Both circular. Take a=2 or 2i, b=3, c=i. The four powers depend on |b±ic| and |a| only. The first ellipse encloses zero with positive orientation, the second misses it. This is the [254 example](../254-octupole/).

The one-setting lower bound leaves open other direction choices, nonorthogonal measurements, extra marginal data and arbitrary joint quantum measurements.

## Which real readings suffice?

No purely linear settings can guarantee sign because conjugation preserves their powers. In the coherent model real analyzers separately in each arm do suffice for |W|. The X,Y pair in each arm gives the three squared magnitudes of M₁₁,M₁₂,M₂₂. Changing just the second pair to the real diagonals gives the two real inner products involving M₁₂. Putting both pairs on the diagonals, opposite labels give |M₁₁−M₂₂|²/4 and hence the last real product. This recovers the real Gram matrix of a,b,c up to scale. Its principal two by two minors give the squares of the brackets needed for the margin test.

There is a normalization trap if we keep only the equal real reading w,w. In absolute units this gives |f(w)|²/L. A constant and exp(2iθ) have identical powers. For the corresponding M=I and M₁₁=1, M₁₂=i, M₂₂=−1 equalize L as above. But **conditional** values for the same readings divide by ||M||²_F/L, which differs. In fact five such conditional samples at θ=jπ/5 for j=0,…,4 always suffice for |W|. The density has frequencies 0,±2,±4 so the five samples determine it by geometric summation. Its mean gives |a|²+(|b|²+|c|²)/2 in units of ||M||²_F. Also |a|²+|b|²+|c|²=||M||²_F/2. The other four real coefficients of the density give |b|²−|c|² and the three real cross products in the same units. This determines the Gram matrix again.

## Exact tests and failure conditions

No scoring pilot. The examples, signs and margins above are analytic choices. Use two independent standard-library implementations without staged inputs. Use exact algebra for equalities and strict decisions. Record cases in `states.csv` and controls in `controls.csv`.

1. Check the angular dipole contractions, including both polarizations and the norm. One method can integrate monomials, the other use a sphere rule exact through degree four with weight 1/15 at each of the six axis ends and 3/40 at each of the eight unit body diagonals. Verify its moments. Verify the direction-integrated analyzer sum independently. Include a nontransverse attempt with u=k as a negative control.
2. Check the cyclic wave, conjugate and rotated wave, and both q states and their conjugates. Test single-photon equality by matrix identity, including the complex off-diagonal terms. Verify full equality of the incoherent columns' outer products within the q pair and also within the conjugate pair, with any needed relabelling of h when conjugating. Check the predicted partner-conditioned fractions.
3. Test the one-setting ambiguities and the constant example. For the elliptic test use s/c=1/8,1/2,7/8,99/100 with each second basis u,v as above at s/c=0,1/2,1. For two linear bases use first X,Y and second at cosines 1,3/5,0 with nonnegative sines. Require equal absolute and conditional powers in all one-setting tests and the indicated windings in the stated frames. Require the constant example's absolute equal-real powers to match at all angles and its conditional values to differ.
4. On all regular states above test the coherent circular differences in two settings, including sign, the aligned dephasing result, real Gram recovery and recovery from the five equal conditional samples. For the latter one may check exact Fourier coefficients and the five-root inversion algebra without evaluating the nodes. Use a separate method to check W from the field. Include the positive constant as a zero-margin regular control and 1+cos(2θ) as a nodal rejection control. At a=2 versus 2i with b=3,c=i, predict identical two-setting powers after aligned complete dephasing if the **first** photon is analyzed circularly and the second linearly. For the q pair predict the calibrated aperture bound certifies both at α=2⁻⁹ radians, and neither at 2⁻⁷. Failure of the sufficient bound implies no conclusion there.

Retain misses. A wrong angular normalization, nonphysical projection or lost label withdraws the corresponding claims. A wrong sign or threshold invalidates the affected recovery. A missing basis class or failed equalities can invalidate the one-setting obstruction independently of the two-setting upper bound. No calculation in this study tests a complete radiative decay model.
