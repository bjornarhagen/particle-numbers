# 181 · Can one changed mark delay settling without bound?

Keep the **exact discrete recurrence**, calibrated velocity and bilinear interpolation of [176](../176-edge/PLAN.md). The pulse at slot 1 has gain q between zero and one. The other pulses at 0,9,16,17,19 stay fixed. The two endpoints are YM of [155](../155-stencil/) and 127Y of [142](../142-hidden/). They have certified permanent winding −2 and −1 from tick 6,000 respectively.

Do these launches have to pass through a long-lived intermediate state? A pair of zeros meeting at one edge could leave the eventual integer unchanged. Instead of following individual zeros we test the time needed to reach a low energy. The following predictions use the endpoint results, separately requiring the full replays of 155 and 142.

* At **each** real time from tick 6,000 on, some intermediate q gives a zero at that time. The required q may vary with time.
* There are two boundary gains 0<q₂≤q₁<1, possibly equal. At both, every half-step energy exceeds .75. The trajectories remain bounded forever.
* For r=1,2, changing qᵣ toward its respective endpoint by 2⁻⁽²¹⁶⁴⁰⁺⁴ⁿ⁾ gives trajectories that keep energy above .74 through tick 6,000+n, for any integer n≥1. Yet they eventually attain energy below .55 and converge to a uniform twist of winding −r. This is a **lower bound** on a delay. We do not predict the tick of a zero or infer that the winding must keep changing while energy remains high.
* For each of those final windings there exists a nonstationary solution of the recurrence defined on **all integer times**, with past lower energy limit above .75, energy at most .55 at tick zero and exponential convergence to one twist in the future.

We give the argument and exact arithmetic tests below. The approach adapts the continuum passage to a limiting orbit in [161](../161-delay/) to a recurrence with nonmonotone energy and no assumed global bound.

## A low-energy region

Use the notation and inequalities of [115](../115-protect/PLAN.md). For neighboring layers b,u use the half-step energy

    H(b,u) = h Σ_j [ |u−b|²/(2d²)
                   + ∇ₕ b · ∇ₕ u/2
                   + (1−|b|²)(1−|u|²)/4 ].

Here h=1/16, d=1/40, γ=.06, g=γd/2, c=d/h=.4 and L=216. All three terms in the bracket are evaluated at the same site. Pairings of complex vectors are real. Summation covers the periodic ring. Write Hᵢ=H(uᵢ₋₁,uᵢ).

Suppose Hᵢ≤.75. Use the budget J=1.04 × .75=.78 and a=1−c²−d²/2 of 115. Require its consecutive-layer distance bound D<.14, midpoint bound S₀<2.85 and layer bound M<3. Take the weaker constants .14, 2.85, 3 throughout. Check the drag, eigenvalue and induction inequalities there. Thus all later energies are at most J and every accumulation point consists of two identical stationary layers. The direct spatial energy estimate for every interpolated polygon p from layer i onward gives

    E(p) = ∫ [|pₓ|²/2 + (1−|p|²)²/4] dx
         ≤ (1+h²/6)(1+(c²+d²·9/2)/a)J < .932.

Each polygon has some radius above .93, since L(1−.93²)²/4>.932. Going from zero to .93 and back costs at least √2 F(.93)>.932 with F(r)=r−r³/3, by integrating |rₓ|(1−r²)/√2 up to that level. No such polygon has a zero. Winding is constant including at the initial checkpoint. This protection holds in an open neighborhood of any such state. One can slightly increase .75 and J together with all the stated strict tests still valid.

### If the winding is −1 or −2

At a stationary accumulation point the polygon energy bound improves to (1+h²/6)J by [125](../125-limits/PLAN.md#1-limit-points-and-their-minimum-radius). This is less than √2(F(.93)−.108), so the minimum radius exceeds s=.108. Otherwise the same two trips would already cost more than the improved bound. For an upper bound K on the magnitude of the phase gradient of a uniform twist use K=4·(22/7)/L. Check √2 s²>hK and use U=1/8 in the [second test of 125](../125-limits/PLAN.md#a-second-test-from-an-exact-energy-identity). Specifically require

    U²(1−U)(1−h²(1−U)/4) > K²,
    D₀ = J/L + hJ√(2hJ)/2,
    D₀ + K²/(2s²) + h²K⁴/(2s⁶) < (1−U)²/4.

These exclude nonuniform stationary radii for the two windings. The final tests K<1 and (1−K²)(1−h²K²/2)>2K² give the convergence argument there, including the overall angle. For ω=2|sin(πr h/L)|/h ≤ K the limiting twist has squared radius 1−ω². Its energy is L(ω²/2−ω⁴/4) ≤ LK²/2 <.37. In particular every such orbit eventually reaches H<.55.

## Two open parameter sets

For r=1,2 let Dᵣ consist of gains in [0,1] that reach H<.55 with W=−r at some finite tick i≥0. Every step is continuous in gain, and the low-energy protection shows that W at this tick is locally constant. Thus Dᵣ is relatively open. The sets are disjoint since every trajectory inside one settles to the corresponding twist. By the two endpoint tests 0∈D₂ and 1∈D₁. Continuity also proves the fixed-time prediction. If at a fixed time beyond both certificates the polygons had no zero for any q, their winding would be constant through the interval, contradicting the endpoint values.

Take [0,q₂) and (q₁,1] to be the respective connected components containing the endpoints. Then 0<q₂≤q₁<1. No claim of equality or monotonicity is needed. At qᵣ there can be no H≤.75. Otherwise protection on a neighborhood would force permanent winding −r there by comparison with nearby points of Dᵣ. This gives H<.55 at a later tick on qᵣ itself by the convergence argument. Membership in Dᵣ contradicts the choice of boundary.

## Why the high-energy part remains bounded

The exact recurrence can increase a very large field without bound. For our successful launches that fact supplies an upper bound. Check both initial layers have radii below two for every q. Suppose a site reaches radius at least 80.5. At the first such tick let M be the greatest radius across that layer. All sites in the preceding layer have smaller radius. At a maximizing site the coefficient of its current value in the update numerator is

    2−2c²+d²(1−M²) < 0.

Subtracting the maximum contribution from both neighbors and the preceding layer, the next maximum is at least

    [(d²(M²−1)−3+g)/(1+g)] M > 1.04 M.

The same argument repeats, so such a trajectory never settles to a twist. Throughout D₁ and D₂ the radii must therefore stay below 80.5. By continuity at every finite time the boundary trajectories also stay within 80.5.

## An explicit time bound

Measure distance between two-layer states by the largest complex modulus of a difference at any site in either layer. The launch distance is at most the gain difference. This follows by bounding the exact pulse and its fixed normalization. On the convex ball of radius R=81, differentiation of the current-site term in the update gives eigenvalues

    2−2c²+d²−j d²|u|²,    j=1 or 3,

before division by 1+g. Use the larger absolute endpoint value, add 2c²+1−g for the neighbors and preceding layer and divide by 1+g. This gives a two-layer Lipschitz bound below 12, since the copied layer has bound one. For H on the same ball a Lipschitz bound below 2²⁸ follows from

    L[4R/d² + 4R/h² + R(1+R²)].

Indeed a difference of size ε changes a velocity by at most 2ε/d, a gradient by at most 2ε/h and a squared radius by at most 2Rε. Expand each product one factor at a time.

For n≥0 set δₙ=2⁻⁽²¹⁶⁴⁰⁺⁴ⁿ⁾. Require

    2²⁸ 12^(6000+n) δₙ < .01.

It suffices to check n=0 since the ratio is 3/4. Around either endpoint or either boundary gain, every gain within δₙ stays within distance 12ⁱδₙ at tick i≤6,000+n. Indeed this is less than .5 and the base orbit lies in radius 80.5. Thus the radius 81 comparison continues inductively. Energy differs by less than .01 at every such tick.

The endpoint upper bounds must both be below .54 at tick 6,000. Then gains within δ₀ of each endpoint on the interval all have H<.55 there. Their polygons cannot have a zero and by continuity share their endpoint winding. Thus q₂>δ₀ and q₁<1−δ₀. In particular q₂−δₙ belongs to D₂ and q₁+δₙ to D₁. All these perturbed trajectories have H>.74 up to and including tick 6,000+n by comparison with their boundary gains.

## Passing to an entire discrete orbit

Fix r. Shift the corresponding perturbed orbits to put their **first** tick with H≤.55 at zero, regardless of winding. Such a tick exists. It must already have W=−r because of protection and the later limit. Its original index tends to infinity with n. All site values are bounded by 80.5, so on this finite grid a diagonal subsequence converges on every finite set of integer times. The limiting orbit solves the recurrence. Its energy is at least .55 at every negative time and at most .55 at zero. Its winding at zero remains −r by the nonzero-radius result. It converges exponentially to a twist of energy below .37, so it is nonstationary.

If its past liminf energy were at most .75, take a second sequence of shifts tending to the remote past with energies approaching that liminf. By the same compactness we obtain another limiting orbit with H≥.55 at every time and H≤.75 at time zero. By strict protection, states near this checkpoint must have the same winding forever. In particular compare to the corresponding unshifted states that eventually reach winding −r. This forces the second limit to have winding −r, hence eventually H<.55. The contradiction proves the strict liminf bound without any monotonicity assumption.

## Arithmetic and rejection tests

Use independent rational arithmetic in two implementations. Save the upper energy bounds, windings and protection flags from the endpoint tests in `endpoints.csv`. Check all inequalities including the pulse normalization, stationary tests and growth argument in `bounds.csv`. Use n=0,1,10,100,1,000,10,000 in `clocks.csv`, recording integer comparisons and binary orders rather than huge fractions.

Challenge the bounds in `controls.csv`. Replace .75 by .76 in the direct polygon estimate with M=3. Replace 80.5 by 80 in the escape test. Try the simpler stationary extremum test g(s²)>K² of 125 using the same s. Replace 4n by 3n in the clock estimate, keeping 12 as the stated step factor. Predict that each change loses its corresponding estimate, the last for sufficiently large n. This would show sensitivity of the bounds alone. A failed required inequality withdraws the dependent implication. No numerical search for a boundary gain or stationary saddle enters the argument.
