# 251 · Is the slope large enough for three calibrated readings?

[249](../249-calibrated/) reduces the sufficiency of three consecutive calibrated costs to an inequality σ<−2.6. We predict that this test holds for the original launch. The numerical pilot in 249, which gave about −3.035, informed our forecast. The test here uses the first derivative of a backward wave with the moving event built into the coordinates.

Require successful full checks of [156](../156-persist/), [183](../183-slips/), [189](../189-perturb/), [250](../250-rayrates/) and their stated prerequisites. Use the Green identity and polynomial methods of [221](../221-adjoint/), the [230 expansion](../230-resonance/), and [239 smoothness argument](../239-unwrap/PLAN.md#smooth-scalar-costs-on-the-varying-family) on the [232 family](../232-subsequences/). Two scripts here will reuse the respective local transforms of the two 221 implementations. They rely on the same analytic calculation and verified earlier field data. They will recompute the triangle at a new nominal time with new source terms.

## A scalar test on traces

Write a dot for differentiation in c, the change to the first sine amplitude, at c=0. Let T be the event time, D₀ the fixed nominal time from 250, and ρ=T/D₀. Keep λ=T/(4π) for the phase coordinate. Use t=D₀−a−b, x=b−a on the fixed triangle a,b≥0, a+b≤D₀. Use u for the physical wave. Put

    W=u(ρt,ρx),      V=χ(ρt,ρx)+ρ̇(t u_t+x u_x)(ρt,ρx),      χ=∂_c u,
    A(W)=17/16−|W|²−2 W Wᵀ,      M=ρ² A(W),
    Ṁ=2ρρ̇ A(W)+ρ² DA(W)[V].

Here W,V are real column vectors and scalar additions to matrices multiply the identity. As in 221, solve for three real two-component backward waves R_X,R_Y,R_U with R_ab=M R. The corner value at a=b=0 and the derivative with respect to b on a=0 are

| Response | Corner | Derivative on the right edge |
|---|---|---|
| X | (0,d) | 0 |
| Y | 0 | ρ d A(W)₁,: /2 |
| U | 0 | −2ρ exp(−ρt/4)(Im W, Re W) |

Use the reflected data on b=0, negating the real component. For each field solve Ṙ_ab=M Ṙ+Ṁ R with the **derivatives of both data**. In particular ḋ=−Ṫ d/4, and the derivative of ρ exp(−ρt/4) is ρ̇(1−ρt/4)exp(−ρt/4).

Let r_X,r_Y,r_U be the second components on a+b=D₀, with coordinate x. For any trace r write its nominal functional on real inputs p as F_r(p)=½∫r(x)p(x) dx on [−D₀,D₀]. Use RMS over the 8π ring for inputs. Then

    ⟨r,s⟩ = 2π∫ r(x)s(x) dx

is the inner product of their nominal representing vectors. The physical functionals apply ρ F_r to p(x) equal to the physical input at position ρx. Therefore their physical Gram matrix is ρ times this nominal matrix.

With the 250 scalars κ=k/s, ν=Z/s, G=i₁/b₁, Δ=(i₂−G b₂)/b₁ use

    B=r_Y−κ r_X,     H=r_U−G r_Y+(Gκ−ν)r_X,
    Ḣ=ṙ_U−G ṙ_Y+(Gκ−ν)ṙ_X−Ġ B+(Gκ̇−ν̇)r_X.

Here H represents I−G B in nominal units. Define Z₀=⟨H,H⟩, Z₁=⟨H,Ḣ⟩ and Z₂=⟨H,B⟩. By [232](../232-subsequences/PLAN.md#the-cost-as-a-function-of-phase) and [242](../242-trace/PLAN.md#the-exact-traces-give-one-more-order),

    L_g=K/√(ρ Z₀),        a_cost=4Δ L_g Z₂/Z₀,
    σ=(dL_g/dλ)/a_cost
      = π [(K̇/K−ρ̇/(2ρ)) Z₀−Z₁]/(Ṫ Δ Z₂).

In the formula for a_cost the physical projection is ⟨I−G B,B⟩ divided by the physical squared norm of I−G B. Its common ρ cancels. The separate factor ρ in L_g contributes its own derivative. Require Z₀,Z₂,Δ>0 and Ṫ<0.

## Estimate a derivative of a residual directly

For any smooth input p of RMS at most one, solve the scaled forward equation ζ_ab=Mζ with initial field zero and velocity iρ p in nominal coordinates. Then ζ is the forward tangent with the damping removed, composed with the scaled coordinates. The derivative ζ̇ at fixed p has source Ṁζ and initial velocity iρ̇ p. Both waves exist at every required point. For periodic energy estimates outside the triangle replace x in W,V by a smooth periodic function equal to x for |x|≤5 and of magnitude ≤6. Such a function is obtained by multiplying x by a smooth cutoff supported in (−6,6). The cone inside the triangle is unchanged. We need no spatial derivatives of p in the estimates.

For an approximate R write r for its trace and E for the total absolute residual action, the sum of the corner, edge and mixed derivative errors as in [221](../221-adjoint/PLAN.md#characteristic-coordinates-and-greens-identity), each multiplied by its local upper bound on |ζ|. Write Ė₁ for the same residual magnitudes multiplied instead by local bounds on |ζ̇|. Let Ė₂ be the sum of the **residuals of the differentiated equations and data**, multiplied by the bounds on |ζ|. This includes Ṁ times the approximate R in the interior equation.

If the trace approximation errors in the nominal norm are ε_R, ε_Rdot, then

    ε_R ≤ E/ρ,
    ε_Rdot ≤ (Ė₁+Ė₂+|ρ̇| ε_R)/ρ.

Indeed the Green identity gives ρ times the nominal functional difference on p as a signed sum of residual actions. Differentiate that identity at fixed p, taking the approximate field to be affine in c with the supplied first derivative. Its values and its derivative are continuous across cell edges. Internal contributions still cancel. The smooth dependence of the true solutions follows from the integral equations in 239. Thus we differentiate an equality of signed quantities before taking bounds. This is why the second estimate controls a derivative without differentiating an inequality.

### Forward energy bounds

Use |ρ−1|≤r/D₀, r=5·10⁻¹³ from 250, and take ρ⁺, ρ̇⁺ to be upper bounds on ρ,|ρ̇|. Use 250 to bound |u|≤3 and global maxima U_t, U_x, U_xx, U_tx of the indicated absolute physical derivatives on the first 78 steps by the coefficient sums plus the corresponding errors. Similarly bound |χ|,|χ_t|,|χ_x| by P,P_t,P_x. Round these maxima up to integers. Use U_tt=U_xx+U_t/2+24 by the equation. A uniform bound on ‖Ṁ‖ is

    C=54ρ⁺ρ̇⁺ + 18(ρ⁺)² [P+ρ̇⁺(5U_t+6U_x)].

On step j the squared radius of W differs from that of the 156 reference at nominal time t and the **same spatial argument as W** by at most 6(5Y_j+r U_t), using |ρt−t|≤r on [0,D₀]. Require 6(5Y_j+r U_t)+27 max|ρ²−1| < 1/64. Hence the energy estimate of 250 applies to exp(−t/4)ζ, with the same growth multiplier g_j. The shifted operator is M+9/4. Its eigenvalues have magnitudes bounded by the 156 maximum using that 1/64 slack.

Use G_j equal to the successive product of g factors up to step j, rounding up to 2⁻¹²⁸ spacing at each multiplication. For the shifted norm of 156 the upper bound at any point of step j is ρ⁺ G_j. Therefore throughout that step

    |ζ| ≤ 20 ρ⁺ G_j,
    |ζ̇| ≤ 20 G_j [ρ̇⁺ + (2/3) C ρ⁺ Σ_{h≤j} g_h/16].

The source in the differentiated energy inequality at step h has RMS ≤(2/3) C ρ⁺ times the **exact** product of growth factors up to h, using the mass 3/2. Multiplication by the current and subsequent factors yields the displayed sum after factoring out the product through j. The 20 covers the Sobolev factor 5 and exp(D₀/4)<4. Use the first j with j/16 at least the maximum nominal t on each cell.

## Physical wave values on each cell

Use the [221 grid and transforms](../221-adjoint/PLAN.md#the-reference-on-each-cell) with D₀ in place of its nominal time. On a cell with lower corner a_i,b_j, widths h,l, use u,v from 0 to 1 so a=a_i+h u,b=b_j+l v. The selected forward step starts at t*=min(77,78−i−j)/16 and covers the required nominal times with |16(t−t*)|≤1. Enforce this also on the full last cells whose physical parts are triangles. Use the same radii estimates at |16(t−t*)|≤1 for the residual integral of each polynomial even if extended back to t*−1/16. Indeed powers keep the same magnitudes on reverse integration and |w|²≤6 still holds for the polynomial.

For clarity use the following uniform backward allowances. Let Y,Y_p,d₁ be the maximum final-step bounds of 250 and I,I_p the largest respective step integrals. Write P₀ for the maximum coefficient sum of the sine tangent polynomials. Over one backward extension take

    Y_b=2(Y+I),     E_b=5 Y_b,
    Y_pb=2(Y_p+I_p+18 E_b P₀/16),
    d_b=2(d₁+27 E_b/16+28 I).

The backward energy exponent per unit time is at most 1/4+15/3, since U≤6, and exp((1/4+5)/16)<2. Require Y_b<1/4096. For the tangent use the coefficient at the actual u and the extra source as in 250. The first derivative estimate integrates backward with exp(1/64)<2. Start from the true errors at the step knot, where the reference and its derivative join exactly. Thus the corresponding bounds hold at both earlier and later nominal times used in that cell.

Apply the 221 polynomial transformation separately to w,w_t,−4i w_x,p. Pad the modes and degrees by zeros where needed. The third array has real coefficients ℓ times those of w. Multiply that transformed polynomial back by i/4. Include every moment, power-series and degree truncation error of 221 with the coefficient sums of each actual transformed input. Besides those errors use the following allowances to cover the physical wave at scaled positions:

    u      E_b+r(U_t+U_x),
    u_t    d_b+E_b/4+r(U_tt+U_tx),
    u_x    d_b+r(U_tx+U_xx),
    χ      5Y_pb+r(P_t+P_x).

Use the first polynomial W₀ for W, with error E. Build V₀ from the last three by the displayed formula for V, using the midpoint of the stored interval for Ṫ divided by D₀ for ρ̇, denoted q. Let e_t,e_x,e_p be their individual error bounds. With e_q=max|ρ̇−q| add e_p+D₀[|q|(e_t+e_x)+e_q(U_t+U_x)] to the coefficient error from forming V₀. Drop total degree 17 and round the rest down to spacing 2⁻⁸⁰. Include all dropped absolute component coefficients and a rounding allowance 306·2⁻⁸⁰. Write E′ for this total V error. Require E<.01,E′<1, so physical and nominal W stay in the radius-seven disk and |V|,|V₀|≤N=P+ρ̇⁺(5U_t+6U_x)+1.

## Matrix and boundary residuals

Use Q=2⁸⁰ and exact real bivariate coefficient products. For the mixed equation approximate M by A₀=A(W₀), Ṁ by 2q A₀+A₁ with A₁=DA(W₀)[V₀]. Put e₀=42E and e₁=42E′+6NE. These bound the differences in A and DA[V] by the cubic derivative estimates. Write Δ_z for the upper bound on |z−z₀| given by ordinary interval operations at a specified nominal z₀. A term z A or z DA[V] may use errors

    C₀(z,z₀)=149 Δ_z+|z₀| e₀,
    C₁(z,z₀)=42N Δ_z+|z₀| e₁.

Use C₀(ρ²,1) for M and C₀(2ρρ̇,2q)+C₁(ρ²,1) for Ṁ. The same rule applies to the Y edge with half the first row, using z=ρd and z=ρ̇d+ρḋ in place of ρ² and 2ρρ̇. Use d₀,d₁ from the midpoints of the stored intervals of d,ḋ and nominal multipliers d₀ and qd₀+d₁. In this paragraph d₁ denotes the nominal damping derivative.

On the right edge use e=exp(−ρt/4) and its nominal polynomial e* of degree 16 from 221 centered at nominal t, with each coefficient rounded down at 1/Q. Set E_e=r/4+20/Q by the same bounds as 250. Define f=ρe, h=ρ̇(1−ρt/4)e. Use f*=e*, h*=q(1−t/4)e*. Then

    E_f=r/D₀+E_e,     E_h=e_q+|q|(E_e+r/4).

Indeed |1−ρt/4|, |1−t/4|≤1. The U derivative data apart from swapping the components and multiplying by −2 are f W and h W+f V. Use edge errors

    2[3 E_f+(1+E_e)E],
    2[3 E_h+|q|(1+E_e)E+N E_f+(1+E_e)E′].

Use d₀,d₁ at the X corner with additional rounding errors 1/Q. Other corner data and both X edge derivatives are zero. Reflect the right edge to the left as in 221.

## Solve six equations and audit all tails

Form continuous cell polynomials of total degree 16, with coefficients at spacing 1/Q and nearest rounding with ties up. Use the [221 recurrence](../221-adjoint/PLAN.md#construct-and-check-the-backward-fields) to integrate each right edge up to that degree and supply the incoming left and top polynomials of each cell. The integrated derivative error on an edge of width l is at most 136/Q plus l times the sum of its data error and all nominal absolute derivative coefficients from degree 16 onward. Use zero for an exact zero derivative.

Retain the exact incoming edge coefficients. For m,n≥1 with m+n≤16 compute in increasing total degree:

    R_{mn}=nearest(h l [A₀ R]_{m−1,n−1}/(mn)),
    Ṙ_{mn}=nearest(h l [A₀ Ṙ+(2q A₀+A₁)R]_{m−1,n−1}/(mn)).

Check both approximate fields are continuous. Use the following integrated residuals per full bounding cell, valid also for cut cells. Start each at Σ mn/Q over those m,n. For each product B X in that equation, let b_i,x_j be absolute component sums over each total degree of the nominal matrix and field respectively. Count both off-diagonal entries. Add

    h l [Σ_{i+j>14} b_i x_j + E_B Σ_j x_j],

with E_B the matrix error. This accounts for all residual coefficients by absolute bounds after the mixed derivative cancels the cell area. Combine corner, edge and integrated cell errors by the differentiated Green estimate above, using both halves of the triangle.

### From trace errors to the final bounds

Use the same exact substitution u=1−v as 221 and integrate all six nominal trace products analytically. For linear combinations use the midpoint of each interval coefficient as nominal. Bound the functional error contribution of a term z r by

    max|z| ε_R + radius(z) ‖r_nom‖.

Apply this directly to B,H, and expand Ḣ as a linear combination of the six traces before bounding it. For products of true traces with nominal norms A,B and errors e,f add an allowance Af+Be+ef around the nominal inner product. Use π between 3.14159 and 3.14160 as in 221, and outward square roots at spacing 2⁻⁸⁰. Use exact rational arithmetic or outward endpoints, rounding scalar bounds and errors outward at spacing 2⁻⁸⁰ when needed. Use exact polynomial arithmetic in both implementations with the rounding rules above.

## Tests and records

1. Predict L_g in (.329,.333), a_cost in (2.55,2.75) and σ in (−3.4,−2.7). Test σ<−2.6 separately. If this last inequality holds, 249 yields a minimum of three consecutive calibrated readings and its sharp error rate. Otherwise report the remaining uncertainty, independently of any other magnitude forecasts.
2. Omit −Ġ B alone from Ḣ. Predict this reverses the sign of σ. Use the identity that the control changes σ by −π Ġ/(Ṫ Δ), and independently check against Z₁+Ġ Z₂. Also drop only ρ̇/(2ρ) from σ. Predict a change in magnitude of more than .05 in the signed result. Dropping either term deliberately changes the mathematical problem.
3. Suppress the inhomogeneous source Ṁ R in the nominal mixed **derivative recurrence** on the first cell only as an algebraic control. Predict the mixed coefficient m=n=1 for X changes by more than 10⁻⁶ in at least one component. Check that omitting ḋ at the corner would violate the exact derivative boundary condition. Neither omission is permitted in the scored Gram calculation.

Keep all per-cell residual allowances in `panels.csv`, nominal trace polynomials in `traces.csv`, functional, Gram and scalar intervals in `bounds.csv` and comparisons in `controls.csv`. The checker must independently reconstruct the transformed fields, verify all mixed recurrences and tails, compare corner and edge budgets, and re-integrate the traces. Preserve misses, including any discrepancy in the sign or effect of an omission. A failure of a regularity or propagation bound withdraws the dependent theorem. The controls test sensitivity of the analytic calculation. They cannot verify an independent physical model or a finite procedure for observing these costs.
