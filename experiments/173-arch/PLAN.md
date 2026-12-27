# 173 · How many turns can hide near one zero?

Use the damped continuum wave and total energy of [170](../170-settle/PLAN.md), at any fixed γ>0 and L≥25. This study allows **arbitrary smooth periodic initial states**, including nonconstant displacement. The nonlinear force and the energy are unchanged.

We predict an exact barrier B(L) with the following properties.

1. Every smooth wave with E≤B(L) has no zero from that time on. It keeps its winding and converges to a uniform twist with the [170 rate](../170-settle/PLAN.md#why-the-limiting-phase-settles). The common finite prefactor need not be the same as in 170.
2. For **every integer m** and every energy budget strictly above B(L), a smooth initial state within budget has winding m and later changes it to m−1 through a single transverse zero. Reversing the transverse velocity in the construction gives the opposite change. This is local in time about the crossing.
3. Among nonvanishing profiles of winding m the static energy infimum is the smaller of the uniform-twist energy and B(L) if that twist exists, and B(L) otherwise. When no such twist exists below or at the barrier, the infimum is not attained.
4. B(L) is strictly less than 2√2/3 on every finite ring here. At L=25 the difference is already below 5 × 10⁻¹⁴. The finite length matters to an exact statement.

No claim about fixed launch families, binary pulses or numerical time stepping follows from the near-barrier crossing examples.

## The least cost of a zero

Write V(r)=(1−r²)²/4 and use the spatial part of the energy

    Eₛ(u) = ∫ [|u_x|²/2 + V(|u|)] dx.

Take complex H¹ profiles, represented by their absolutely continuous periodic versions in one dimension. A profile meeting zero has the same potential as its radius r=|u| and at least its gradient cost. Truncating the radius to min(r,1) can only reduce this energy. Hence first minimize over nonnegative radii with a zero and maximum b≤1. If they vanish at the chosen seam, each arc from that seam to a maximum pays both the baseline potential V(b) per unit length and a cost from the remaining potential and the gradient. The arithmetic-geometric mean inequality gives

    Eₛ(u) ≥ Λ_L(b) = L V(b) + 2∫₀ᵇ √(2(V(r)−V(b))) dr.

This only uses the total variation bound along each arc. The radius need not be monotone.

For 0<b<1 the derivative of Λ_L is V′(b)(L−ℓ(b)), where

    ℓ(b) = 2∫₀ᵇ dr / √(2(V(r)−V(b)))
         = 2√2 ∫₀^(π/2) [2−b²(1+sin² θ)]^(−1/2) dθ.

For differentiation, substitute r=bt to fix the interval. The integrands and their differentiated versions are bounded locally in b by constants times (1−t)^(−1/2). The terms from scaling the integral of g(r,b)=√(2(V(r)−V(b))) add to the integral of ∂ₜ[t g(bt,b)], whose boundary contribution vanishes. The remaining term uses ∂_b g=−V′(b)/g at fixed r. The expression for ℓ uses r=b sin θ. It increases strictly from π to infinity, with positive derivative. Thus for L>π, Λ_L has its unique minimum at the solution b_L of ℓ(b_L)=L. Continuity covers b=0,1.

This minimum is attained by one arch R. Start at zero at x=0, rise to b_L according to R′=√(2(V(R)−V(b_L))), then reflect evenly to return to zero at x=L. The rise takes L/2. This is the smooth solution of R″=V′(R) on the interval, with reflection about L/2 and odd extension across each endpoint by uniqueness of the ordinary differential equation. In particular

    R′(0)=c=√(2(V(0)−V(b_L)))>0,     R′(L)=−c.

As a periodic real profile it belongs to H¹. The two one-sided spatial derivatives disagree at the seam. Define **B(L)=Λ_L(b_L)=Eₛ(R)**.

Equality in the original bound requires a radius ≤1 since truncation is strictly cheaper otherwise. Its maximum must be b_L. Equality in both arc estimates gives |r′|=√(2(V(r)−V(b_L))) almost everywhere and monotonicity below the maximum. Separating variables up to any level below b_L shows the rise and fall already use all the length, leaving no plateau. The zero is unique on the ring. Equality in the gradient estimate then forces constant complex phase on the connected open interval where the radius is positive. Thus every zero profile attaining B is this arch up to translation and phase. **No C¹ periodic profile with a zero attains B.** This regularity distinction is needed for protection at equality.

## How close is B(L) to the infinite-length value?

Put η=1−b_L². Using x=cos θ gives

    L/(2√2) = ∫₀¹ dx / [√(1−x²) √((1−η)x²+2η)].

Bound the second radicand below by x²+η and above by x²+2η. A lower estimate for the integral is asinh(1/√(2η))≥log(√2/√η). For the upper estimate, split 1/√(1−x²) into 1 and its excess over 1. The first term contributes at most asinh(1/√η)≤log((1+√2)/√η). The second contributes at most

    ∫₀¹ (1/√(1−x²)−1) dx/x = log 2

by x=sin θ and integration of tan(θ/2). Thus

    2 exp(−L/√2) ≤ η ≤ 24 exp(−L/√2).

In particular Lη² tends to zero. Dominated convergence in the radial integral gives B(∞)=√2 ∫₀¹(1−r²)dr=2√2/3. Differentiating the minimum with respect to L yields B′(L)=V(b_L)=η²/4 because Λ_L is stationary in b at b_L. Integration gives

    exp(−√2 L)/√2 ≤ 2√2/3 − B(L) ≤ 144 exp(−√2 L)/√2.

## Protection including equality

For smooth data E≤B, no profile at any later time can have a zero. The energy decreases or stays constant and C¹ profiles cannot attain the zero bound. Extend the [170 stationary classification](../170-settle/PLAN.md#why-there-is-only-one-possible-shape-for-each-winding) as follows.

For a stationary solution with E≤B, the maximum radius b now exceeds .955 since 25(1−.955⁴)/4>2√2/3. If the minimum a<b, constant current j and stress still give |j|≥ab²/2. The angular cost exceeds √2 a since π(.955)²/2>√2. The radial part retains L V(b), and contributes the additional integral in Λ_L(b) from a to b. The omitted portion from 0 to a is at most √2 a. Thus E>Λ_L(b)≥B, impossible. This leaves only the uniform twists, with κ=2πm/L, ρ²=1−κ²>0 and κ²<1−.955²<.1.

For the uniform approach argument of 170, late-time limits in H¹ alone would not exclude the arch at equality. But the forced remainders used there are uniformly bounded in H². At every fixed translated time their strong H¹ limit belongs to H² by weak compactness, since the free part decays to zero. Its spatial derivative is continuous by one-dimensional embedding. Hence every profile along the entire limiting solution has no zero even at E=B. The winding is fixed. Stationary accumulation points at both temporal ends obey the same classification and have the same energy. The compactness argument, the strict local estimates using κ²<.1 and the uniform exponential convergence conclusion of 170 all follow as before.

## A crossing between any adjacent integers

Take an integer m and 0<h≤1. Let q=2m−1 and δ=h/q². Choose a smooth nondecreasing step S on the real line with S=0 before 1/8, S=1 after 7/8 and 0≤S′≤2. For instance, let S′ be the convolution of twice the indicator of [1/4,3/4] with a nonnegative smooth bump supported on [−1/8,1/8] of integral one. Integrate from the left. At the proposed crossing time zero prescribe

    u(0,x)=R(x) exp(i qπ S(x/δ)),        u_t(0,x)=i h/L.

The initial field near x=0 equals R and near x=L equals −R. The odd extension of R at zero and R(L−x)=R(x) give a smooth periodic join. This operation changes the least-cost profile's direction on one side of the seam and adds a small amount of angular energy. Since |R′|≤1/√2, the radius obeys R(x)≤x/√2. The excess energy is bounded by

    (1/2)∫₀^δ (x²/2) (2qπ/δ)² dx + h²/(2L)
        = π² h/3 + h²/(2L) < 4h.

We use a short interval both before and after time zero. The [local wave argument](../138-refine/README.md#smoothness-and-the-reach-of-the-pulses) applies with smooth initial displacement and either sign of the damping by time reversal. For nonconstant initial displacement the free term in the transformed equation also contains the two translated half-copies of that displacement. A contraction on sufficiently short cones still works. The determinant of (u_t,u_x) as real columns at the seam is −hc/L<0. The inverse function theorem gives one isolated transverse zero there. By compactness no other zero occurs in a sufficiently short time interval.

To read the winding, remove a short open arc centered at the seam of radius less than δ/8. The argument gain on the complementary interval tends to qπ as t→0, since the field there stays uniformly away from zero for this fixed m,h. On the removed arc the real coordinate increases strictly with x for small |t| because u_x(0,0)=c>0 and we can shrink the arc. It crosses the imaginary axis exactly once. The imaginary part at that crossing has derivative h/L at t=0 since the spatial derivative there is real. For t<0 the arc goes from the negative to the positive real side through the lower half-plane at its axis crossing. Its argument gain tends to +π. For t>0 the crossing is above the origin and the gain tends to −π. These limits also follow by using separate angle branches in the left and right half-planes. Integer winding just before the zero is therefore (q+1)/2=m and just after it (q−1)/2=m−1.

Given excess budget ε>0 choose 4h<ε, then choose the launch time just before the crossing by energy continuity. Both sides then have energy below B(L)+ε. There is no common positive time window claimed as m increases or h decreases.

As a control set u_t=0 in these crossing data. In an open arc around the seam the data coincide with a stationary signed arch extended across its zero. By uniqueness on characteristic cones the seam stays zero for an interval. The phase flip alone gives no transverse event.

## The infimum at each integer

For winding m let I_m be the infimum of Eₛ over nonvanishing periodic H¹ profiles. The crossing construction gives I_m≤B(L) using just the spatial part of the energy before the crossing. A uniform twist exists if |κ|<1, κ=2πm/L, and has energy E_m=L(2κ²−κ⁴)/4.

If I_m<B(L), take a minimizing sequence. Its energies bound its H¹ norms as in 170. Weak H¹ compactness and uniform convergence on a subsequence give a limit with energy at most I_m by lower semicontinuity and continuity of the potential. This profile has no zero by the H¹ barrier, so the uniform limit keeps winding m. It attains I_m. Small H¹ variations preserve nonvanishing and winding, so the first variation gives the stationary equation weakly. The equation then gives a classical solution by continuity of the profile. The stationary classification forces a uniform twist of energy I_m.

The same stationarity argument applies to any nonvanishing profile attaining equality I_m=B(L). Thus I_m=min(E_m,B(L)) with E_m treated as infinity when |κ|≥1. The infimum is attained exactly when a uniform twist exists and E_m≤B(L). Since all upper witnesses are smooth or are arbitrarily closely approached by smooth profiles, the infimum and attainment conclusions hold also in the smooth class.

## Tests and failure conditions

Use rational arithmetic including directed bounds on √2, π and exponentials. Save four tables and check them independently. The analytic arguments, in particular the zero at equality, its regularity and the transverse crossing, also need mathematical review.

* In `bounds.csv` verify all constant estimates, including the revised stationary comparison at .955, the exponential prefactor 24 and a uniform bound on the angular and kinetic excess. Use 25/8<π<22/7 as in 170.
* In `lengths.csv` enclose 2√2/3−B(L) and B(L) for L=25,8π,216. Predict positive gaps in each, below 5 × 10⁻¹⁴ in all three cases. Compute every magnitude with an attained infimum and check the first excluded magnitude by the monotonicity of E_m in |κ|<1. Predict 0,1 at L=25 and 8π and 0,…,3 at L=216. Report any interval too wide to decide.
* In `turns.csv` use m=−137,−3,0,1,2,3,4,7,137 and h=10⁻¹,10⁻⁸,10⁻⁴⁰. Verify both velocity signs, the predicted turns, the energy estimates and δ. In particular m=137 should be possible arbitrarily close above the barrier despite lacking a smooth energy minimizer there. This test uses the formulas, without sampling a wave near its zero. The proof is independent of any special arithmetic property of 137.
* In `controls.csv` check each m at h=1/10. Removing the transverse velocity gives the stationary behavior at the seam described above. Replacing q by q+1 breaks the spatial derivative match at the seam. Omitting the factor q² from the denominator of δ gives a weaker energy comparison. Predict that it fails the same excess test for |q|≥3. This last failure concerns the estimate alone. Also test L=3 as a short-ring exclusion. Then ℓ(b)>L throughout the open interval, Λ_L increases there, and the zero profile itself attains the minimum L/4. Protection at equality fails on that ring.
