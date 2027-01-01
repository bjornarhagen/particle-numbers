# Audit of the traveling detector and its resolution

Experimental internal review · 1 January 2027

Experimental · [Summary and comparison](CALIBRATION.md) · [Displacement solver](displacement.py)

## Predictions before the audit runs

I expect the signs, ordered transfer and original integer margin to survive independent checking. I will replay the supplied runs and use an independent solver in displacement variables. In the weak regime, the integral of p_L should have the sign of (−1)^L times the product of the amplitudes. Changing just one sign should reverse the output exactly. In particular changing a late input sign should leave every earlier u unchanged. Any missing input should kill the final response exactly. For the two-stage integer example L=2, N=3, (3,−2,2), the ideal calibrated answer is −12. Compare two grids and reject the numerical check if the finer result is over 0.05 away from −12, if refinement increases the discrepancy, or if an amplitude sign change violates the predicted symmetry by more than 10⁻⁹ in calibrated units. Reversing arrival order should suppress the normalized output below 0.01 on the finer grid. A numerical pass alone cannot certify the continuum error.

I also predict that one can remove the factor (30T)^L from the squared inverse-coupling prescription by estimating the detector only after each free pulse. Take T=L, A=1+15T/4 and δ=2ε/15. On the integer launch family I expect the absolute final profile error, divided by δ^L, to be bounded by x/(1−x) with x=(46/15) A ε² T⁴. In particular the integer calibration should already work with inverse coupling ceil(T² max(16,11 sqrt(T N^(L+1)))). Check the constants by independent exact arithmetic and compare the resulting gains. The proof must account for both directions, residual forces everywhere, signed and zero inputs, and the last read interval.

## Sharper prediction before the independent solver

The first estimate ignored finite propagation in the left-moving direction. The final measurement sees only x−t≥−1. There I expect the original coarse bootstrap to work up to ε≤1/(16T). For the i-th forward transfer one needs estimates only through x+t≤2i+1. I predict that replacing the earlier x by

    x = (23/8) ε² (5/4 + 3T/10)

still bounds the normalized error by x/(1−x). This gives the stronger integer calibration

    D = max(16T, ceil sqrt((33+8T) N^(L+1))),     ε=1/D.

Test the stronger rule alongside the original one, including T=2, N=3 with D=37 outside the earlier theorem's range. Separately check the post-encounter volumes and characteristic lengths using exact inequalities. Failure of the proposed proof would invalidate this extension, even if both numerical solvers pass.

## Verdict

**The original continuum estimates and signed rounding argument hold.** A smaller inverse coupling suffices. Let T=L≥1 be the number of encounters, N≥1 the bound on the magnitude of each integer and n=N^(L+1). For the specified polynomial pulses a sufficient choice is

    D = max(16T, ceil sqrt((33+8T)n)),     ε=1/D.

Use the same final signed gain and area as in the original calibration. The absolute error after scaling is at most 15/64 before adding readout noise. The derivation is below. For L=2 and N=3, D drops from 29,930 to 37. The sufficient readout gain drops by a factor of about 654,350. Resolution is still expensive at high depth. At ε≤1/(16T), even without the capacity adjustment, the ideal continuum area has relative error below 1/30 for every nonzero product of the specified pulse family. These are sufficient bounds for one designed system and make no optimality claim.

The exact equations have another control. **Every out-of-order permutation of the disjoint gate pulses gives identically zero final motion.** The small residual in the split simulation of reversed order is a discretization effect. A second solver that evolves deviations from free travel gives zero in all 29 nontrivial permutations at depths two through four.

## Independent sign and energy audit

The notation is that of [the propagation model](TRAVELLING.md) and [the integer calibration](RESOLUTION.md). All statements concern the real line, dimensionless unit speeds and finite times. Write

    pᵢ = −uᵢ,ₜ,      qᵢ = uᵢ,ₓ − ε uᵢ₊₁ vᵢ₊₁,
    aⱼ = vⱼ,ₜ,       bⱼ = −vⱼ,ₓ.

There are u fields from 0 through L and v fields from 1 through L. Drop missing terms. For each j the interaction contributes the following three time derivatives at fixed displacements.

    qⱼ₋₁,ₜ  += ε(vⱼ pⱼ − uⱼ aⱼ)
    pⱼ,ₜ    += −ε vⱼ qⱼ₋₁
    aⱼ,ₜ    += ε uⱼ qⱼ₋₁

Their dot product with (qⱼ₋₁,pⱼ,aⱼ) is zero. The remaining equations transport each pair (p,q) and (a,b) with time derivatives (−∂ₓ second,−∂ₓ first). Hence the density E equal to half the sum of all four sets of squares satisfies

    ∂ₜE + ∂ₓ(Σ pᵢqᵢ + Σ aⱼbⱼ) = 0.

In displacement variables these signs give uᵢ,ₜₜ=qᵢ,ₓ+εvᵢ qᵢ₋₁ and vⱼ,ₜₜ=vⱼ,ₓₓ+εuⱼqⱼ₋₁. In particular (pᵢ+qᵢ)/2 receives −εvᵢqᵢ₋₁/2 in the right-moving direction. A full passage of gᵢ(x+t) on x=ξ+t introduces another factor 1/2. The coefficient is −ε/4 at each stage. Measuring uᵢ,ₜ itself would change the final sign once.

The comparison evolution drops the q reaction and replaces vᵢ by gᵢ(x+t) in the p equation. Denote its solution with bars. For the ordered preparations

    p₀=q₀=f at t=0,        supp f ⊂ [−1,0],
    vᵢ=gᵢ, vᵢ,ₜ=gᵢ′,        supp gᵢ ⊂ [2i−2,2i−1],

the left component of stage i−1 vanishes on the support of gᵢ, while its right component has finished the previous integral along each measured ray. In fact its left component carries gᵢ₋₁(x+t) as a factor. The same separation holds after the last pulse on x=T+ξ, −1≤ξ≤0. Thus

    p̄_L(T+ξ,T) = q̄_L(T+ξ,T) = (−ε/4)^L f(ξ) ∏ᵢ ∫ gᵢ.

As a check on the original loose estimate set r=4εT. The normalized forward error coefficient is εT/r=1/4. The free-wave replacement contributes at most εT³r^(2i−1)/2 ≤ 2ε²T⁴, and the q reaction at most ε T(2+5T)r ≤ 28ε²T⁴. Their geometric sum is ≤40ε²T⁴ in units of 2rⁱ. The original margin 25/96 and the tabulated conservative noise cutoffs are consistent with this bound.

### Why an estimate on the observed region suffices

The narrower proof below uses existence on the whole line at larger couplings than the original bootstrap. Here is a continuation argument. For continuous compact initial wave variables the characteristic system for p,q,a,b,uᵢ (i≥1),v has locally Lipschitz polynomial sources and bounded propagation speed. The integral equations give a unique local continuous solution by contraction on a short interval. The spatial strain identities persist in the distributional sense by differentiating them in time. The energy identity follows directly by integrating squares along the transport characteristics, so no second derivative of an initial profile is needed. The wave variables have bounded support on bounded time intervals.

Write H for total energy. While the solution exists, ||pᵢ||₂, ||qᵢ||₂, ||aⱼ||₂, ||bⱼ||₂ are at most √(2H). Integration of the velocities bounds ||uᵢ||₂ for i≥1 and ||vⱼ||₂ on any fixed time interval. The one-dimensional inequality ||w||∞²≤2||w||₂||wₓ||₂ first bounds vⱼ. Then uᵢ,ₓ=qᵢ+εuᵢ₊₁vᵢ₊₁ is bounded in L², which bounds uᵢ for i≥1 in supremum norm. The equation never needs a bound on the displacement u₀ itself. With these displacement bounds, the sources for p,q,a,b are linear in those wave variables with bounded coefficients. Integration on characteristics and Gronwall's inequality prevent finite-time blowup of their suprema. This permits continuation to any finite T for each finite L and ε. The small coupling below controls the reading error.

### Exact signs, zeros and ordering

Choose independent signs σ₀,…,σ_L for the launch profiles and put τᵢ=σ₀⋯σᵢ. Then uᵢ,pᵢ,qᵢ transform by τᵢ, and vⱼ,aⱼ,bⱼ by σⱼ. The identities τⱼ σⱼ=τⱼ₋₁ and τⱼ τⱼ₋₁=σⱼ verify every interaction. Uniqueness gives this symmetry of the full nonlinear evolution. The output changes by the sign of the product. When any launch vanishes identically its sign can be reversed without changing the data, so the final motion vanishes exactly. A sign-changing pulse with zero area need not vanish.

Write ξ=x−t, z=x+t. The characteristic past has ξ′≥ξ and z′≤z. If the j-th gate begins at z=d, stage j vanishes for z<d. In that past region the truncated chain through j−1 can be continued by zero u at all later stages and free v at all later stages. This solves the equations there since gⱼ=0, even when other gates start earlier. Uniqueness proves the support assertion.

Now suppose gate j+1 ends before gate j starts. Solve just through j. The product gⱼ₊₁(z)qⱼ vanishes everywhere by the support assertion. Appending zero u and free v at all subsequent stages solves the entire system. Thus the output is identically zero at every time and every coupling. Every nonidentity permutation of disjoint ordered gate slots contains such an adjacent descent. This argument concerns reassigning the slots to stages. Exchanging two amplitudes while leaving all slots correctly ordered is a different operation.

## A sharper profile bound on the measured region

For the rest of the proof use |f|≤1 and the ordered integer pulse family, with |gᵢ|≤1, |gᵢ′|≤16/5 and ∫|gᵢ|≤8/15. The bump 16s²(1−s)² on [0,1] has area 8/15 and maximum absolute derivative 16/(3√3)<16/5. All uᵢ and their velocities for i≥1 start at zero.

### First bound on the region ξ≥−1

The fields p,q,uᵢ for i≥1 and v−g(x+t), a−g′(x+t) vanish for ξ>0, as does the incident p₀,q₀ there. This follows by comparing with the free v solution in that characteristic past. On the region ξ≥−1, a vertical time segment therefore accumulates a nonzero uᵢ velocity during at most one time unit. A backward wave cone intersects the active region in an interval of width at most one at each earlier time.

Take ε≤1/(16T), r=4εT≤1/4. Temporarily assume |pᵢ|,|qᵢ|≤2rⁱ and |vⱼ|≤2, |aⱼ|≤5 in that region up to a given time. Then |uᵢ|≤2rⁱ. The forced wave formula with source ε uⱼ qⱼ₋₁ gives

    |vⱼ−gⱼ(z)| ≤ 2εT r^(2j−1) ≤ 1/32,
    |aⱼ−gⱼ′(z)| ≤ 4εT r^(2j−1) ≤ 1/16.

The first estimate integrates over width at most one, with the wave kernel factor 1/2. The second uses the two boundary rays. For the p,q pair the forward contribution or initial data is at most rⁱ since 4εT/r=1. The q reaction adds at most 14 εT r^(i+1). The assumptions thus improve strictly, and continuity gives

    |pᵢ|, |qᵢ| ≤ (39/32)rⁱ ≤ (5/4)rⁱ,       |vⱼ|+|aⱼ| ≤ 9/2.

All estimates are on a region containing the entire characteristic past of the final readout.

### Restrict the required time of each encounter

Let δ=2ε/15 and Dᵢ be the region

    0≤t≤T,     ξ≥−1,     z≤2i+1.

It contains the part of stage i needed for the next free pulse. D_L contains the final readout. On Dᵢ define βᵢ as an upper bound in units δⁱ for the two residual sources

    Fᵢ = −ε(vᵢ−gᵢ(z))qᵢ₋₁,       Jᵢ = ε(vᵢ₊₁ pᵢ₊₁−uᵢ₊₁aᵢ₊₁).

Specifically take the supremum over target points of the sum of the integrals of |Fᵢ|+|Jᵢ| on both past characteristics, multiplied by 1/(2δⁱ). Here F₀=J_L=0. This finite number measures only the direct residual contributions. Put C=1+Σβᵢ.

Above z=2i−1 in Dᵢ, the free left contribution vanishes because gᵢ(z)=0. Along a right ray the free multiplier is at most ε∫|gᵢ|/4≤δ. Its nonzero source sees stage i−1 only where 2i−2≤z≤2i−1, inside Dᵢ₋₁ and after that preceding pulse. Induction starting at stage zero therefore bounds both |pᵢ| and |qᵢ| there by δⁱ(1+Σ_{k≤i} βₖ). Subtracting the comparison equations gives the same bound on each error with the initial 1 removed.

Inside Dᵢ before this pulse is over, the right contribution has the same bound. A left ray has constant z and spends at most 1/2 unit of time in −1≤ξ≤0. Its additional free contribution is at most (ε/4)δ^(i−1) C. Since ε/(4δ)=15/8, everywhere on Dᵢ we have

    |pᵢ|, |qᵢ| ≤ M C δⁱ,      |uᵢ| ≤ M C δⁱ  (i≥1),      M=23/8.

The displacement bound uses the vertical time window again. The left contribution can be large during an encounter. Its free part disappears from the propagation estimate after that encounter.

### Sum both residuals

For i≥1, the source of vᵢ−gᵢ is supported where ξ≤0 and z≥2i−2. In the past of Dᵢ the relevant rectangle in (ξ,z) has widths at most 1 and 3. The space-time Jacobian is 1/2 and the forced wave kernel contributes another 1/2. Therefore

    |vᵢ−gᵢ(z)| ≤ (3/4) ε M C δⁱ (5/4)r^(i−1).

The factor (5/4)r^(i−1) bounds qᵢ₋₁ on the entire wedge, including points outside Dᵢ₋₁. The source Fᵢ has the same support restrictions. Its right and left characteristic lengths are at most 3/2 and 1/2. Their half-sum is at most one. Using the coarse bound on qᵢ₋₁ once more, summing over i≥1 and using r≤1/4 gives a total contribution to Σβᵢ at most

    (3/4)(5/4)² ε² M C /(1−r²) ≤ (5/4) ε² M C.

For Jᵢ, the next stage vanishes until z≥2i. The relevant rectangle now has widths 1 and 1. Each characteristic length is at most 1/2. The Dᵢ₊₁ bound on the next p,u and the coarse bound on |v|+|a| give at most

    (1/2) ε (9/2) M C δ = (3/10) ε² M C

per stage after dividing by δⁱ. There are T such sources. Consequently

    C−1 ≤ x C,       x = (23/8) ε²(5/4+3T/10).

Here x<1 for every T≥1 at ε≤1/(16T). At the final target z=2T+ξ≥2T−1 the post-encounter induction applies. Both errors satisfy

    |p_L−p̄_L|, |q_L−q̄_L| ≤ δ^L x/(1−x).

The earlier tentative coefficient (46/15)(1+15T/4)ε²T⁴ is larger for every T≥1. Its predicted estimate follows whenever that coefficient is below one. The stated earlier integer prescription meets this condition.

## Rounding and resolution

Supply f(x)=(m₀/N)φ(−x) and gᵢ(x)=(mᵢ/N)φ(x−2i+2) with integer |mᵢ|≤N and φ the specified bump. Write n=N^(L+1). Multiply the integral of p_L over [T−1,T] at time T by the signed gain

    (−1)^L G,       G = (15/8) n δ^(−L) = (4D)^L (15N/8)^(L+1).

The ideal result is ∏ mᵢ. The actual scaled error is at most b=(15/8)n x/(1−x). Choose D as in the verdict. Since 9(23/8)(5/4+3T/10)≤33+8T, we have nx≤1/9 and b≤15/64. An additional absolute area error strictly below (1/2−b)/G preserves the exact nearest integer. No tolerance for arbitrary changes to input shapes, timing or dynamics follows from this calculation.

| L | N | Original D | New D | New G approximately | Additional absolute area error safe below |
|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 263 | 16 | 900 | 4.07×10⁻⁴ |
| 2 | 3 | 29,930 | 37 | 3.90×10⁶ | 7.76×10⁻⁸ |
| 3 | 3 | 1,659,817 | 68 | 2.01×10¹⁰ | 1.47×10⁻¹¹ |
| 4 | 5 | 309,114,038 | 451 | 7.67×10¹⁷ | 3.87×10⁻¹⁹ |
| 8 | 10 | 161,152,179,145,731,721 | 311,449 | 1.66×10⁶⁰ | 1.78×10⁻⁶¹ |

The margins use the individual x values and round downward. The verification checks the old and new budgets on 2,112 pairs. The new estimate removes the factor (30T)^(L/2) from the previous sufficient inverse coupling. The signal still contains δ^L, and n itself grows exponentially for fixed N>1. This does not establish a speed or precision advantage over conventional arithmetic.


## Relative error and exact signs at fixed coupling

A stronger corollary uses the individual launch amplitudes. Suppose the profiles have the integer pulse shapes with arbitrary real signed amplitudes of magnitude at most one. Denote their magnitudes by λ₀,…,λ_L and let Aᵢ be the product of the magnitudes through index i. Zero launch amplitudes have already been handled exactly.

Replace δⁱ by Aᵢδⁱ in the definition of βᵢ and in the subsequent induction. The initial bound is now λ₀. The free right and left transfers acquire a factor λᵢ from gᵢ, so the induction still holds. The estimate for Fᵢ gains Aᵢ from uᵢ and cancels it against the new normalization. The two bounds on qᵢ₋₁ used there remain the coarse absolute bounds. For Jᵢ the extra factor Aᵢ₊₁/Aᵢ=λᵢ₊₁ is at most one. Thus the same x gives

    |p_L−p̄_L|, |q_L−q̄_L| ≤ A_L δ^L x/(1−x).

Since the ideal area has magnitude (8/15) A_L δ^L, the relative area error is at most (15/8)x/(1−x). At every ε≤1/(16T) we have x≤713/40960, attained in this bound at T=1 and ε=1/16. Hence the relative error is below 1/30 for **all nonzero amplitudes**, independent of the capacity N. The calibrated sign is correct, even without tightening the coupling as N grows. This is a signal-relative guarantee under the ideal dynamics. A fixed absolute noise floor can still hide the smallest products.

If a smaller bound B≥1 on the absolute product is known in advance, replace n by B in the rule for D while leaving the actual gain normalization unchanged. This follows because the calibrated absolute error is bounded by (15/8)|∏ mᵢ| x/(1−x). For a sparse set of possible outcomes, nearest-outcome decoding may require even less. For example, if every nonzero product magnitude is a power of two then a relative error below 1/30 identifies the nearest signed power of two without changing D=16T. Exact zero is handled separately. These improvements require the stated restrictions on the inputs.

## Numerical audit

The original propagation and resolution verifier and audit script outputs agree byte for byte with both sets of supplied evidence on replay. The split solver preserves the discrete sum of squares by construction. Its displacement increments and rotations do not enforce exact continuum strain identities at each substep. The second supplied solver computes the correct signed forces in first-order form.

My [independent solver](displacement.py) evolves the displacements minus the known free waves. It uses centered differences for the spatial derivatives of strains and products, and a leapfrog wave update with Δt=Δx. The initial residuals and first forcing vanish for the supplied data. The two force terms in the u equation are −ε∂ₓ(uᵢ₊₁vᵢ₊₁) and +εvᵢqᵢ₋₁. I used the exact incident free gradient for q₀. The velocity at T uses centered time differences and the area uses the trapezoidal rule. This gives a distinct check of sign and energy and avoids the free-displacement error below.

At ε=1/16 and 128 cells per unit the positive normalized integrals were 0.999934735, 0.999871041 and 0.999798697 for one, two and three stages. The last two are stress tests outside even the sharper bound. The finite-grid answers differ from those of the split method on the fourth decimal scale. A discrete energy check alone cannot settle a small correction.

For the signed input (3,−2,2), N=3, the exact target is −12.

| D | 64 cells per unit | 128 | 256 |
|---:|---:|---:|---:|
| 29,930 | −11.9999978541 | −11.9999998657 | −11.9999999915 |
| 37 | −11.9998887303 | −11.9998908844 | −11.9998910458 |

The last sign flip changed only the expected components. Additional fixed-coupling checks used magnitudes 1, 2⁻³, 2⁻⁹ and 2⁻²⁰ at depths one through four with alternating signs and D=16T. The largest observed relative area error was below 0.000066. Deleting any input gave zero, as did all 29 nontrivial gate permutations of depths two through four. The proof supplies the rounding guarantee. No finite-grid truncation bound is claimed.

### Why the split solver reports a small reversed-order reading

A free pulse in the original splitting starts with a centered slope and advances v by two half increments using the old and shifted slopes. With h=1/n define Δ²g(x)=g(x+h)−2g(x)+g(x−h). Telescoping the updates after a whole number of steps gives

    v(x,t) = g(x+t) + [Δ²g(x+t)−Δ²g(x)]/4.

After passage a small stationary term −Δ²g(x)/4 remains on the original support. Its size is O(h²) for the specified pulse. This term can overlap a later wave even when the ideal free pulse cannot. The independent script checks this identity exactly on four dyadic grids. Calling the original propagation verifier's `solve(n,1/16,[1,1,1],timing=[2,0])[2]` gives the following additional control.

| n | Reversed normalized reading | n² times reading |
|---:|---:|---:|
| 32 | 5.02858×10⁻⁴ | 0.51493 |
| 64 | 1.31578×10⁻⁴ | 0.53894 |
| 128 | 3.33924×10⁻⁵ | 0.54710 |
| 256 | 8.39526×10⁻⁶ | 0.55019 |

The observed scaling is consistent with this source of leakage. Other discretization effects may also contribute. The exact vanishing theorem settles the continuum endpoint independently of the numerical mechanism.

## Workflow and replay

Run `python3 -B displacement.py` with NumPy 2 and assertions enabled and compare with [displacement.txt](displacement.txt). The solver has no dependency on the two supplied implementations. Reproduce their original outputs separately from their own instructions. For future simulations, include a case where finite propagation proves the result is exactly zero and check the raw free displacement after passage. A small energy drift can coexist with visible error in a weak readout.
