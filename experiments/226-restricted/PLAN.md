# 226 · The two original frequencies give only one slope control

For [156's wave](../156-persist/), let the RMS of a smooth vertical velocity change be at most ρ. Give the part outside one or two chosen frequencies a much smaller RMS allowance τ>0 with τ/ρ→0. Does reaching W<−2 cost peak height of order 1/ρ or 1/τ?

**Prediction.** The original frequencies 1,2 together require the more expensive rate 1/τ. Many other pairs, including 3,5 and 6,11, admit the cheaper rate 1/ρ. The exception results from translation around the ring. We also expect an unusual cancellation for mode 20, reducing the constant in its 1/τ cost.

Use exactly the [217](../217-variational/PLAN.md) continuum model and signed winding convention,

    U_tt + (1/2)U_t = U_xx + (1−|U|²)U,
    U(0,x)=1,   U_t(0,x)=i [2 sin θ+sin(2θ)+b(x)],    θ=x/4,   x modulo 8π.

Here b is real, smooth and periodic. Let E be the real span of the chosen frequencies, including both sine and cosine, with only a constant at zero. P_E is orthogonal projection for mean square on the circle. Set

    A=max |b|,   ‖b‖₀≤ρ,    ‖b−P_E b‖₀≤τ.

There is no maximum frequency. The last condition is an RMS bound on the remaining frequencies. Throughout ρ→0 and τ may be any strictly positive function with τ/ρ→0. A hard frequency cutoff is different, as in [195](../195-bands/).

Write B,I for the **moving** linear measurements of 217 at the unchanged launch, K=|4k−2Ps|/d for the positive numerator of the cost and B_n=B(cos(nθ)), I_n=I(cos(nθ)). These functionals vanish on odd signals. Denote the unrestricted RMS dual norm by ‖·‖*.

A threshold for tA below means that for each fixed C strictly below it, tA≤C forbids W<−2 for sufficiently small ρ. For each fixed C strictly above it, tA≤C permits every finite walk from 0 to −1 in unit steps, in distinct time order and with no other events, for sufficiently small ρ. Here t means the specified budget, either τ or ρ. Thus the threshold is also the limit of the infimum of tA for any particular such walk visiting W<−2. Equality and uniform lower bounds on the time gaps remain open.

## One chosen frequency

For E at mode n with B_n≠0, predict the threshold for **τA** is

    L_n=K / ‖I−γ_n B‖*,       γ_n=I_n/B_n.

The denominator is at least S₀>0 by 217. The horizontal slope condition can be enforced using the chosen cosine at negligible cost to the **remaining** budget. There is also a peak-independent obstruction. If winding ever leaves {0,−1}, the chosen cosine amplitude has to be O(τ), even though the larger RMS budget would permit order ρ.

### First restrict the dominant cosine

Decompose b=o+c f+e, where o is the chosen sine part, f=cos(nθ) and e is orthogonal to E. The sine is absent at n=0. By 199's smooth dependence and 183's single simple zero, the smooth launch with o+c f has exactly one event near the original, with uniform local inverse and regularity bounds for all sufficiently small coefficients. The 156 protection beyond time 13 applies to all changes considered here.

At this moving event write b₁ for the real spatial derivative. For c=0 that derivative is exactly zero by reflection-conjugation of the odd launch. At (o,c)=(0,0) its c derivative is B_n≠0. Thus |b₁|≥|c| |B_n|/2 near the unchanged launch by integrating the derivative from zero at fixed o.

Restoring i e changes the field and its real first derivatives uniformly by O(τ) through time 13. This follows from 214's damped integral representation and Cauchy–Schwarz on e. No bound on its pointwise value is needed because the free term is purely imaginary. Compact exclusion and local invertibility therefore confine all events to O(τ) from the smooth launch's event. In a sufficiently large strip of that order the real zero curve is again a time graph, with the imaginary value q on the graph negative and positive respectively at the two ends. Indeed the smooth graph slope in q tends to the positive original s, and the perturbed graph moves by at most O(τ) in time with the field uniformly close. Here one can compare the perturbed field to the smooth field at the same point and only shift the smooth field in time.

If the time graph is monotone with nonvanishing derivative, every regular time has at most one sublevel component. It touches an endpoint and so contributes only 0 or −1 by the [209 degree count](../209-curvature/PLAN.md#why-two-turns-backward-is-a-limit). Other zero-free times follow by continuity. Any departure from {0,−1} thus forces the derivative to vanish on the strip. The actual real spatial derivative is then zero there. C¹ closeness of the real component and bounded smooth second derivatives imply b₁=O(τ), proving c=O(τ).

### Necessary cost

Suppose W<−2 along a sequence with τA≤C. Use the smooth background containing o alone, centered at its own event (T_o,0), and write p=(c f+e)/τ. By the preceding argument p has bounded RMS and ‖p−P_E p‖₀≤1. The added peak relative to this background is at most A+O(ρ).

Apply the uniform strip argument of [217](../217-variational/PLAN.md#why-a-deep-excursion-forces-the-slope-constraint) with τ instead of ρ. The proof uses only bounded RMS on p for its error terms. The smooth odd backgrounds retain all the needed symmetries. Their time and spatial derivatives of every fixed order remain uniformly bounded on compact times, v_o<0 stays away from zero and s_o>0 stays away from zero. Uniformity follows from smooth dependence in these finitely many parameters as in [199](../199-imaginary/PLAN.md). In particular the spatial and temporal Hölder estimates for the tangent and its real first derivatives and the quadratic field and real first derivative remainders are uniform.

The slope and conversion responses B_o,I_o computed at this background differ from B,I by o(1) in RMS operator norm. To see this, compare the two tangent equations for the same p. Their free terms agree and the source coefficient difference is uniformly O(ρ). The integral inequality and endpoint formulas give O(ρ) differences for the tangent field and its real first derivatives. Evaluating at the shifted event or incoming rays then costs O(√ρ) by their uniform Hölder bounds. The smooth factors in the responses converge as well. This argument also works when o uses both of the original sine waves below.

Consequently the shrinking strip gives B_o(p)=o(1), hence B(p)=o(1), and

    |I_o(p)| ≤ |(I−γ_n B)(p−P_E p)|+o(1) ≤ ‖I−γ_n B‖*+o(1).

The first inequality uses vanishing on the chosen cosine and every sine. In [217's second derivative comparison](../217-variational/PLAN.md#keep-the-coefficient-that-can-multiply-a-large-peak), all constants k_o,s_o,P_o,d_o,v_o converge to their original values. The two fixed samples of the remainder have absolute value at most A+O(ρ), so their scaled mean has magnitude at most C+o(1). Thus C<L_n would again force the negative derivative used in 209 and rule out W<−2.

### Sufficient cost

Fix C>L_n. Choose a smooth even p orthogonal to E with ‖p‖₀<1 and (I−γ_n B)(p)>K/C. This is possible by density, projection and choice of sign since the functional vanishes on E and on odd inputs. Put

    r=p−B(p)f/B_n,    B(r)=0,    I(r)>K/C.

Use the smooth background o+τr+β f. We may take o=0 or any prescribed sine coefficient with ‖o‖₀≤ρ/2. Impose zero real spatial slope at the moving event by the implicit function theorem in β using B_n≠0. Then β=o(τ) uniformly. Indeed at τ=0 the correction vanishes for every such o by symmetry, and its τ derivative at the original launch is zero since B(r)=0. Continuity and integration in τ give the stated bound. The sum of the two signed conversion integrals vanishes at τ=0 by the same symmetry. After the correction that sum equals τ I(r)+o(τ).

This leaves a fixed positive fraction of τ for the remaining-frequency budget and uses at most ρ/2+O(τ) of the total RMS. The smooth peak is O(ρ) for fixed p. Use 217's sufficient construction with the actual conversion sum. With the pulse profiles fixed before narrowing them, the leading peak multiplied by τ tends to at most K/I(r)<C. More explicitly choose the rank term small enough that its peak is at most one. Then shrink the final physical width to meet the leftover RMS allowance and realize the requested walk. The remaining-frequency part has norm at most the full added pulse norm. The sufficiently small ρ threshold can be chosen independently of the walk.

## Why modes 1 and 2 act as one

Translating the original velocity 2 sin θ+sin(2θ) does not change either moving measurement. The derivative with respect to a physical shift is (cos θ+cos(2θ))/2. Hence exactly

    B₁+B₂=0,         I₁+I₂=0.

When B₂≠0 the two ratios coincide. In fact even with **both** frequencies admitted in E the threshold for τA is L₂.

For necessity translate the entire changed launch so the first harmonic of its full velocity is a pure positive sine. The original amplitude there is two, so the required shift is O(ρ). This preserves winding, and the part e outside E is simply translated with unchanged RMS. Relative to the original launch the new peak differs from A by at most O(ρ), by smoothness of the original velocity. The remaining perturbation takes the form

    o+c cos(2θ)+e,

with o an O(ρ) combination of the two original sines. The previous necessity proof applies, with (I−γ₂ B) vanishing on all of E. In particular the cosine coefficient c in these shifted coordinates must be O(τ) for any winding outside {0,−1}. For sufficiency it is enough to use the single mode 2 construction, since admitting mode 1 too can only make the off-band constraint weaker. Every assertion here includes the case of arbitrarily small positive τ. No inference at τ=0 is necessary.

## Other pairs

Suppose for a fixed band E the restrictions of B and I to E are linearly independent. Put S_E=‖I|_{E∩ker B}‖*. Then the threshold for **ρA** is K/S_E. Indeed in 217's necessity proof the normalized direction b/ρ lies within τ/ρ=o(1) of E. Projection then correction by a fixed direction in E with nonzero B changes I by o(1) and leaves norm at most 1+o(1). This gives the same obstruction with S_E. For sufficiency choose the smooth preparation and its zero-slope correction in E, which is possible by independence. Choose the final pulses with total RMS smaller than τ and within the reserved margin of the ρ budget. Width may depend on τ without affecting the leading peak cost. This proves both directions for every such fixed finite E.

## Calibration

Following 221's binary64 pilot, use the 156 reference on characteristic triangles at 256 and 512 subdivisions per edge, with the same 221 parameter values and trapezoidal rules. On the initial line also integrate against cos(nθ) at n=0,…,64. Estimate the single residual cost L_n and the two-mode K/S_E from the nominal matrix. A naming collision after the first resolution stopped the shared pilot loop. The 512 case ran separately and was also used to examine the component responses.

For (1,2) the apparent cost K/S_E grew from roughly 2,488 to 9,950. This suggested the exact translation check above. The two best estimated pairs at both resolutions were (6,11) and (3,5), with costs near 2.6445 and 2.6521 on the finer triangle. Mode 20 gave the lowest single residual cost estimate, about .0235 then .0201. At the finer resolution its B value .00385 was a difference of terms about .04120 and .03734. These are exploratory selections. They do not supply bounds and there was no search above 64.

## Tests of the residual scale

Use the fully checked [221](../221-adjoint/) and [225](../225-halforder/) data, the RMS parts only. Write m₀=1 and m_n=2 for n>0. For each n=0,…,64 use the 225 centers b_n,i_n for the nominal approximations and their errors e_B,n,e_I,n **before** functional errors. Take H=I+4B, h_n=i_n+4b_n, e_H,n=e_I,n+4e_B,n. For the true B_n,H_n use these centers and respective errors enlarged by q_n ε_B and q_n ε_H*, where q₀=1,q_n=.71 otherwise and ε_H* is the shared-coefficient estimate from 221. This uses ‖cos(nθ)‖₀≤q_n. For B_n excluding zero set γ_n=H_n/B_n−4 by interval operations.

With γ★ the coefficient of orthogonal projection of I onto B in the full RMS dual space,

    γ★=−√(‖I‖*²−S₀²)/‖B‖*,
    ‖I−γ_n B‖*²=S₀²+‖B‖*²(γ_n−γ★)².

The negative sign follows from 221's B₄>0, I₄<−S₀, since |I₄−γ★ B₄|≤S₀. Check these prerequisites using 221's enclosures. Use interval arithmetic in both expressions and divide K by the second norm to obtain L_n. Keep indeterminate rows when B_n includes zero.

Predict all 65 B_n intervals exclude zero, the B and H sums at 1,2 both include zero and L₁,L₂ overlap between .70 and .81. Expect mode 20 alone to have L_n<.04 with .01<L₂₀, and L₄>1.05. Distinguish comparison among resolved rows from a global win if any row remains open.

## Tests of the full scale

For each pair 0≤a<b≤64 and for each prefix 0 through m at m=2,4,8,16,32,64, restrict to the even part of E. Let [x,y]=Σ_{n in E} m_n x_n y_n, for arrays of unnormalized cosine responses. Write |x|=√[x,x]. This gives the RMS dual norm of a response on the even subspace. Use

    β=−[h,b]/[b,b],    R=|h+β b|,
    r_B=|e_B|+ε_B,     r_H=|e_H|+ε_H*.

Here b as an array denotes the B centers. The nominal response h+β b is perpendicular to b. If |b|>r_B, the sine of the angle between b and the true B restricted to E is at most r_B/|b|, since the distance of b to the true line is at most r_B. Thus after projecting onto the true null space its norm lies between R[1−(r_B/|b|)²] and R.

Add r_H+|β|r_B to the upper bound, subtract it from the lower and clamp the latter at zero. Indeed on the true null space the true H+βB equals I. The norm comparison uses the triangle inequality on that space only. A positive lower bound certifies independence and gives a finite upper bound on K/S_E. A zero lower bound still permits a lower cost estimate if the pair were independent. For (1,2) require the interval to include zero. Record no finite full-scale upper bound there and apply the separate exact identity.

For (6,11) and (3,5) test a tighter comparison. Use the true field responses X,Y of [221](../221-adjoint/PLAN.md#the-three-linear-responses). In that notation B=Y−(k/s)X. On ker B the absolute X response on unit inputs from E is at most ‖Y|_E‖*/min|k/s|. Thus in the last term of ε_H* replace the bound on ‖X̂‖ by the smaller of that bound and

    ‖Y|_E‖*/min|k/s| + ε_X.

Estimate ‖Y|_E‖* by the cosine center norm plus the norm of the coefficient error allowances plus ε_Y as above. Include both versions of the comparison for these two pairs.

Predict K/S_E is between 2.5 and 2.8 for these two pairs and its lower bound exceeds 2.70 for every other pair. Predict the tighter calculation places (6,11) strictly ahead of (3,5). Keep any overlap in the original test. Also check nondegenerate pairs (0,4) and (1,4), expecting costs between 4 and 5, and between 6 and 7, respectively. For each prefix expect finite bounds with strict improvement in the cost as m increases. Predict at m=64 the cost is less than 1.06 C₀.

## Numerical details and controls

For Y at n=3,5,6,11,20 and X at n=20 use 221's polynomial traces directly. Exactly integrate each nominal trace r against the degree-128 cosine polynomial at n x₀/4 with prefactor 1/2. Round the center down at spacing 2⁻⁸⁰. Bound the nominal coefficient error by

    2⁻⁸⁰ + [25¹²⁹/129! + 3·10⁻¹¹(1+5n/4)] ∫ |r| dx₀ /2,

using the sum over pieces of width times Σ_j |r_j|/(j+1) for the integral. This uses |n x₀/4|≤25 and the unknown λ as in 225. Add q_n ε_Y or q_n ε_X to test the true component signals individually. At 20 require overlap of the signed sum Y₂₀−(k/s)X₂₀ with the independent B₂₀ estimate. Predict Y₂₀>0, the second signed term negative, both of magnitude over .03, and |B₂₀| below 15% of either term. A small B₂₀ permits a large I gain from correcting slope without spending the τ budget on that cosine. It also requires small enough τ/ρ to fit its potentially large coefficient in the ρ budget.

Use two independent exact implementations. Round square roots down and up to spacing 2⁻⁸⁰, keeping exact rational expressions otherwise. For recording large rationals it is acceptable to round displayed bounds out at spacing 2⁻⁸⁰ after the calculations. Use `bands.csv` for single-mode and prefix tests, `pairs.csv` for both pair methods as specified, and `controls.csv` for comparisons and component responses. Include every miss and unresolved comparison. A numerical failure removes only the dependent bounds. Failure of the smooth-background, translation or uniform-strip arguments would affect the associated threshold regardless of the numerical checks.
