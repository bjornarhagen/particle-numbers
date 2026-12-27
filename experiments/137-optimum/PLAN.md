# 137 · The true optimum and a retention that loses a pair forever

This is a **follow-up to the failed prediction in [135](../135-margins/)**. We used its unexpected closest pair, factored the resulting polynomials, and ran in-memory pilots to locate a new optimum. One pilot sorted interval bounds around the proposed crossing. A second used bins at a nearby dyadic retention. Both indicated the same two closest pairs. The claims and numerical targets here are known from that exploration. The purpose of this run is to provide reproducible proofs with independent implementations.

Keep the [135 normalization](../135-margins/PLAN.md#one-fixed-experiment) and its 10,966 oriented six-mark rotation classes on 27 slots. For retention r in [0,1], let Pₜ be the sum of cubes, Wₜ = 1 + … + r^(t−1), Hₜ = Pₜ/(27 Wₜ³), and D the largest absolute H difference in the first eighteen readings. Write δ for the smallest D among all pairs.

* **A** is the [126](../126-gaps/) pair, masks 4334097 and 4333841, in that order for signs.
* **B** is the pair from 135, masks 2244897 and 2245129, oriented so the first has marks at 0,5,8,14,17,21 and the second at 0,3,9,14,17,21.

## One permanent ambiguity

The two B rings have identical pair counts C. Form the [134 difference polynomial](../134-six/README.md#every-positive-rational-retention-other-than-one-works-in-a-full-lap)

    F(x,y,z) = Σ_{u,v,s>0, u+v+s=27} ΔT(u,u+v) x^u y^v z^s,

where T(j,w) counts starts with marks at offsets 0,j,w and Δ means first minus second. Check all coefficients of the following identity.

    f(x,y) = x⁵ − xy⁴ − y⁵,
    F(x,y,z) = (xyz)³ (x−y)(y−z)(z−x) f(x,y) f(y,z) f(z,x).

Let β be the unique root of β⁴+β⁵=1 between zero and one, near 0.856675. Existence and uniqueness follow from monotonicity and the endpoint values. The rational root test excludes every rational number in (0,1). Since f(1,β)=0, all coefficients of F(1,β,z) vanish.

To see what this means for the sensor, set P₀=0, and for w ≥ 1 put

    L_w = Σ_{j=1}^{w−1} ΔT(j,w) r^(w−j).

For 1 ≤ w < 27, L_w is the coefficient of z^(27−w) in F(1,r,z). For every w, cancellation of terms missing an endpoint, as in [134](../134-six/PLAN.md#a-single-exact-retention), gives

    ΔP_{w+1} − (1+r³) ΔP_w + r³ ΔP_{w−1} = 6 r^w L_w.

Repeated positions cause no problem because their triple count is a pair count and cancels. Thus L_w = 0 at β through the first lap.

**Continue past a lap.** Write w=27m+a with 0 ≤ a < 27. If a=0 all terms reduce to pair counts. Otherwise periodicity and shifting the triple origin give

    L_w = (Σ_{k=0}^m r^(27k)) L_a + r^a (Σ_{k=0}^{m−1} r^(27k)) L_{27−a}.

Indeed interior positions of residue j with 0<j<a contribute the first group. Those at a+j with 0<j<27−a satisfy T(a+j,a)=T(j,27−a) and give the second. Residues 0 and a cancel. Every L_w therefore vanishes at β. Since ΔP₀=ΔP₁=0, the recurrence proves that **all** future readings agree there. The factor identity is checked by finite integer arithmetic. The extension in time is a written deduction.

## A sharp upper bound from two pairs

For A, ΔPₜ vanishes through t=17, then equals 6r²⁵(1−r). Hence its separation is

    G(r) = 6r²⁵(1−r) / (27 W₁₈³).

For B, the first twelve raw gaps vanish. At t=13 the signed gap equals −R, with

    R(r) = 6r¹⁵(1−r)(r⁴+r⁵−1),      C₁₃(r) = R(r) / (27 W₁₃³).

On I=[0.88,0.90], R is positive and C₁₃ is strictly increasing. The weighted mean of 0 through 12 under decreasing weights is at most six by pairing j with 12−j. Thus r W₁₃′/W₁₃ ≤ 6, giving the positive lower bound

    C₁₃′/C₁₃ ≥ −3/0.88 − 1/0.10 + (4·0.88³ + 5·0.88⁴)/(0.90⁴ + 0.90⁵ − 1).

We also need the other five readings of B to give **strictly smaller** differences on I. The driver computes every raw polynomial and divides by −R exactly for t=14 through 18, writing ΔPₜ=−R Bₜ. Split I into eight equal closed intervals [l,h]. Bound Bₜ by interval evaluation of its nested polynomial, from the leading coefficient down. If the largest absolute bound times W₁₃(h)³ is below Wₜ(l)³, this proves the required inequality on that interval. The checker uses a different test. Substitute r=(88+90u)/(100+100u) into each polynomial to be proved positive and clear the denominator. Strictly positive coefficients cover u≥0 including the limiting endpoint via the leading coefficient. Apply this to R, the numerator of C₁₃′, and R Wₜ³ ± ΔPₜ W₁₃³.

Let α be the solution near 0.897579294393 to

    (r⁴ + r⁵ − 1) W₁₈³ = r¹⁰ W₁₃³.

This is the crossing C₁₃=G. By [135](../135-margins/PLAN.md#upper-bound-from-one-pair), G peaks only once near 0.891222. At that peak C₁₃<G. Check opposite signs of the crossing equation at consecutive multiples of 10⁻¹⁴ to the right of the peak, with the upper endpoint below 0.90. Thus α is the only crossing to the right of the peak in I, by strict monotonicity there.

* For r ≤ 0.88, G(r) ≤ G(0.88) < G(0.90) < G(α).
* For 0.88 ≤ r < α, the B separation is C₁₃(r) < C₁₃(α) = G(α).
* For r > α, G(r) < G(α).

Thus δ(r)<G(α) for all r≠α. The remaining task is to prove that no third pair spoils the bound at α.

## Independently exclude all other pairs

The driver reuses [135's direct readings and interval grouping](../135-margins/margins.py). In the bracket [l,h] of length 10⁻¹⁴ about α, sort by lower bounds and split on gaps above the upper bound 6h²⁵(1−l)/(27 W₁₈(l)³). Check every remaining comparison with interval bounds. Require that only A and B can come this close.

The checker builds the catalog by cyclic lists of gaps, evaluates the endpoint recurrence at P/2⁶⁴ with P=16557415529528220299 and compares neighboring bins of width 2.7 × 10⁻⁶. Verify that (P+1)/2⁶⁴ completes a nested bracket about α. The [135 derivative bound](../135-margins/PLAN.md#two-exhaustive-tests) limits the change of any D across this interval to 102/P. Require G(P/2⁶⁴)+102/P strictly below the bin width. For every pair other than A and B retained by the bins, check at least one absolute difference exceeds the bin width. This excludes all other pairs at α, since G decreases on the bracket.

Save the nonzero coefficients of F in `terms.csv`. In `intervals.csv` record the two root brackets [p/q,(p+1)/q] and bounds for δ at each root, rounded outward in units of 10⁻¹⁸. The proof concerns normalized cubic histories with a fixed known retention. It implies no general optimality for other sensors or ring sizes.
