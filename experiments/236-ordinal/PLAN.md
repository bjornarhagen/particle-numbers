# 236 · Recovering a crossing time by counting rises

Use only comparisons of neighboring single-frequency peak costs from [226](../226-restricted/). Can this recover the time T at which the unchanged [156](../156-persist/) wave first slips? Predict **yes**, for this specific wave, without a generic-parameter assumption. We will also test a second method using twelve consecutive cost values, which needs more precision at each index.

These are inverse statements about the mathematical sequence of limiting costs. An observer would have to establish such costs from changes to the launch. Neither proof gives a way to measure an exact infimum with finitely many launches. The [183](../183-slips/) event time is already known much more accurately than what we expect from the first 64 costs.

## Predictions and setting

Fix the original launch (c=0) in [232](../232-subsequences/PLAN.md). In particular L_n is the limiting least peak times the residual RMS allowance for integer winding below −2, with **one** frequency n given a larger RMS allowance. Take those limits before taking n→∞. Use only the formula at n where B_n≠0. At any other index we allow an arbitrary finite value, or a missing entry, in the ordinal test below.

Write λ=T/(4π), α=πλ, so .387<λ<.388. Let observed values y_n obey |y_n−L_n|≤η/n at defined entries, with arbitrary errors inside those bounds. Count the rises y_{n+1}>y_n at n=N,…,2N−1. Ties count as zero. Where a comparison is unavailable, assign either zero or one and retain the actual indices.

Predict the fraction of rises is **λ+O(1/N)** for all sufficiently small fixed η≥0. We give a sharp threshold η★ below. In particular we predict η=1 works. Above the threshold there are allowed errors that spoil even convergence to λ. This will also rule out a universal guarantee for fixed nonvanishing absolute precision. The coefficient in the O(1/N) bound is not estimated. Additional erasures at h_N indices among N through 2N can change the count by at most 2h_N, so a vanishing fraction of additional erasures still permits convergence.

## Ordinary indices

Use [232's notation](../232-subsequences/PLAN.md#the-cost-as-a-function-of-phase) K,S₀,A,G,γ★,D=γ★−G>0, Δ>0, β>0, H(z), L_g. In particular

    F(r) = K / √[S₀²+A²(r−γ★)²],      L_n=F(I_n/B_n),     L_g=F(G),
    a = 4Δ F′(G) = 4K A² D Δ / (S₀²+A² D²)^(3/2) > 0.

Put x_n={nλ} in [0,1) and h=sin(πnλ). Whenever n|h| is sufficiently large, the [230 expansion](../230-resonance/PLAN.md#a-two-term-expansion) gives B_n≠0 and

    L_n = L_g + (a/n) cot(πx_n) + O((n|h|)⁻²).             (1)

Indeed multiply both responses by n/(4h). The resulting denominator is b₁+4 b₂ cot(πx_n)/n+O(1/(n²|h|)), bounded away from zero for n|h| large. The numerator has i₁,i₂ in the same positions. Their ratio has linear coefficient 4Δ. Taylor expansion of F gives (1) uniformly on the indicated range.

For a small fixed δ>0 call an index ordinary if its phase x_n is at least δ from both endpoints. When n,n+1 are both ordinary the leading difference in the costs, multiplied by n/a, is

    cot(πx_{n+1})−cot(πx_n)
        = −sin α / [sin(πx_n) sin(πx_n+α)]

with an O(1/n) error. Its sign is positive exactly at a wrap, when floor((n+1)λ)−floor(nλ)=1. The error from observation in the scaled difference is at most 2η/a.

On a wrap the leading magnitude is at least 2 cot(α/2), by the minimum of cos α−cos(2πx_n+α). Without a wrap it is minimized at the available phases closest to x★=(1−λ)/2. Put

    d = 1                     if λ is irrational,
        1                     if λ=p/r reduced and r−p even,
        cos(π/r)              if λ=p/r reduced and r−p odd,
    η★ = a sin α / (cos α+d).

The infimum leading magnitude on nonwrap steps is 2η★/a. For irrational λ the phases are dense. Indeed a pair of close residues gives a positive iterate whose rotation step modulo one is a small nonzero signed number. Its successive multiples come within that step size of every point. For rational λ, residues form the r-grid and x★ is either on the grid or halfway between neighbors. By the [230 spacing](../230-resonance/) r≥312047, so the closest grid points are interior nonwrap phases. Since λ<1/2 and cos α>0, the wrap lower bound is strictly larger. Thus if η<η★ every such ordinary pair has the correct sign for all sufficiently large n, uniformly at fixed δ.

## Pair the comparisons near a phase node

Choose δ small enough that every exceptional index, meaning x_n within δ of 0 or 1, has two ordinary neighbors. Their distances from the endpoints are bounded below independently of any further decrease in δ. Their observed costs lie within C₁/n of L_g by (1), for a fixed C₁. The two floor increments at n−1 and n add to one. If |L_n−L_g|>(C₁+η)/n the two observed comparisons also give one rise together, even when it appears on the other step.

For n|h|≥R with R sufficiently large, (1) gives

    |L_n−L_g| ≥ a/(4n|h|)

at these exceptional indices. Here |cos(πx_n)|≥1/2 and the remainder can consume at most half this leading lower estimate. Diminish δ once more so a/(4|h|)>C₁+η throughout this strip. This leaves only n|h|<R, including any B_n=0 at sufficiently large n.

Let p be the nearest integer to nλ and w=n(nλ−p), so |w|≤R/2. As in [232](../232-subsequences/), where z_n=(n/4)tan(πnλ)=πw/4+O(n⁻²), the normalized response vector is

    n²(B_n,I_n)/(16 cos(πnλ)) = (b₁z_n+b₂, i₁z_n+i₂)+O(1/n).

On the fixed bounded w range the limiting vector stays uniformly away from zero. The expression for cost using both vector components is Lipschitz there since it uses an absolute value and a smooth denominator bounded away from zero. Hence L_n=H(πw/4)+O(1/n) when B_n≠0.

The only finite solution of H(z)=L_g is z★=Δ/(2D)−β. Indeed H(z)=F(G+Δ/(z+β)), and equality requires the other ratio γ★+D. The solution is simple, and z★<0 since 230 gives G<i₂/b₂<2γ★−G. If B_n=0 the normalized vector instead gives z_n=−β+O(1/n). By compactness and simplicity, all possible failures of the paired count therefore satisfy one of two estimates

    w=c+O(1/n),          c=4z★/π or c=−4β/π,             (2)

with both c fixed and nonzero.

Only **O(1)** indices in [N,2N] can satisfy (2). For each, p/n differs from λ by O(1/N²). There are O(1) distinct reduced fractions of this form since any two differ by at least 1/(4N²). Fix one and write it as r. Then p/n=r implies |(λ−r)−c/n²|≤C₂/N³. On [N,2N] the derivative of c/n² has magnitude at least |c|/(4N³), so the set of such n has bounded diameter, uniformly in the fraction. This includes possible undefined entries. It does not rely on any typicality assumption about λ.

The paired edges for isolated exceptional indices are disjoint. At the block boundaries at most two edges need separate treatment. The total number of rises is therefore

    floor(2Nλ)−floor(Nλ)+O(1) = Nλ+O(1).

This proves the predicted inverse estimate. No explicit N at which observations must be accurate is asserted.

## Why too much noise breaks the estimator

Suppose η>η★. Choose η′ between η★ and min(η,a cot(α/2)). In a sufficiently small open interval around x★ there are available phases for which the downward leading magnitude is strictly less than 2η′/a with a fixed margin. In the rational case include a nearest grid point. As λ∈(.387,.388) and r≥312047 if rational, this can be done inside (.29,.32), where the preceding and following edges are ordinary wraps and the central edge is an ordinary drop. In the irrational case such an interval receives visits with bounded gaps. Indeed some finite initial segment of rotations is a sufficiently fine net by the density argument, and any translate of that segment is equally fine. In the rational case visits recur periodically.

At each selected n use errors −η′/n and +η′/(n+1) on the two endpoints, zero elsewhere. The chosen edges have no common endpoint. Both adjacent edges remain rises by the wrap margin. Every selected drop becomes a rise for sufficiently large n. Compared to the unperturbed rise count this adds a positive fraction in all sufficiently long blocks. Thus η★ is sharp under strict comparisons. We leave the equality case open.

## A second estimator with only twelve observations

Suppose the cost values themselves are available with errors O(1/n²). Take any block from n=N through N+11. Let 2δ₁ be a positive lower bound on the distance of mλ to integers for every m=1,…,11. The 230 calculation supplies one such bound and we test a stronger short-range one. At most one phase has distance <δ₁ to the nearest integer. Thus in at least two of the three disjoint consecutive groups of four, all entries are defined for N sufficiently large and

    y_{N+j} = L_g + (a/N) cot(πx_{N+j}) + O(1/N²).

For each group make the cross ratio

    r(y)=(y₀−y₁)(y₂−y₃)/[(y₀−y₂)(y₁−y₃)],

where subscripts are local. Use zero for an unavailable entry in the sense of assigning the **whole ratio** zero if any entry is missing or if its denominator vanishes. On either good group, after subtracting the common value and rescaling by N/a, each denominator difference stays bounded away from zero because |sin(2α)|>0. The cotangents are bounded by the spacing. Using the difference of cotangents, all four individual sine factors cancel from the leading cross ratio, leaving

    r(y)=sin²(α)/sin²(2α)+O(1/N)=1/(4 cos² α)+O(1/N).

The median of the three ratios has the same bound, even if the remaining group gives an arbitrary number. Since λ is known to lie inside (0,1/2), this recovers λ with O(1/N) error by applying arccos(1/(2√r))/π near the true ratio. The same reasoning gives convergence with o(1/n) observation errors but without this rate. It gives no such guarantee under constant times 1/n errors. Extra erasures may invalidate a second group. With e additional erased indices one can instead take 2e+3 groups and require spacing up to 4(2e+3)−1, available from 230 while 4(2e+3)≤312047.

## Tests before scoring

These numerical targets use the scales in 230 and 232. The comparisons through 64 reuse the already published 226 modes and are retrospective tests. We have not searched for windows giving close estimates. They check what survives at modest frequencies and with the widths of the existing certificates. These tests cannot establish the asymptotic formulas.

1. In `constants.csv` take T in [4.8707084490,4.8707084492], λ, D, Δ, β from 232, K,A,S₀ from 221, G from 230 and γ★ from 226. Require overlap of γ★−G with D. Check the bounds on λ and both negative values z★,−β. Use 230's N=312047 and δ>0 there for the denominator condition. Separately compute twice δ₁ as the minimum distance to integers of the intervals mλ over 1≤m≤11. Predict 2δ₁>.05. Enclose sin α and cos α by degree-24 Taylor polynomials evaluated at the midpoint with error (5/4)²⁵/25! plus half the α interval width. Verify 1.4<η★<5 and the weaker 1<η★<6. Bound d in [1−(22/7)²/(2·312047²),1]. Check η★ is at most 1+10⁻¹⁰ times a tan(α/2) by canceling common factors first. Predict the target ratio 1/(4 cos² α) lies in (2,2.2).
2. In `actual.csv` for every n=1,…,63 compare y_n and y_{n+1} using the 226 enclosures. Record 1 for a forced rise, 0 for a forced non-rise and −1 for unresolved. Also record the wrap from λ and whether the comparison below could survive added errors up to 1/n at both indices (use the respective index for each budget). In blocks N=4,8,16,32 count forced rises and add unresolved edges for a conservative upper count. Compare these bounds with the exact wrap count, with and without extra errors. Keep all mismatches. Predict at N=32 that over half the uninflated edges are resolved and at most four *resolved* edges disagree with the wrap. Predict at least half the edges are unresolved with the added error. No approach to λ is assumed at these sizes.
3. In `robust.csv` use the actual intervals to check three disjoint groups of four at each starting index 1,13,25,37,49,53. Use direct interval arithmetic for the cross ratios, treating any denominator interval containing zero as unbounded uncertainty in both directions. Bound the median by the medians of lower and upper endpoints respectively. Predict at least one median will have a finite interval, but none will fit wholly within .05 of the target. Record overlaps, unbounded results and exclusions. Wide readings are inconclusive rather than confirmations.
4. Stress the geometry in the same file using a synthetic exact rational surrogate with cot α=3/8, hence target 73/36. Use relative phase cotangents at j=0,…,11 with initial values −1, 0, 1 or chosen so index j=0,4,8 respectively is an exact node. Generate by the recurrence c→(u c−1)/(c+u), u=cot α, extended over infinity. Set y_{N+j}=1/3+3c_j/(N+j)+e_j, with N=256,4096,65536. Use errors 0 or (−1)^j/(N+j)². At a node test both a missing value and replacement by 10⁶, with one trial per error pattern if there is no node. Predict the absolute median error is <100/N each time. Use the two same error patterns at u=1 starting with a missing node at j=0. Here the phase repeats every four indices. Predict all three ratios are unavailable and the zero fallback misses the true value 1/2. This is a control against dropping the spacing condition. These are tests of the algebra and implementation, not simulated data from the wave.
5. In `controls.csv` keep all comparisons. Require two independent implementations with rational arithmetic. Round square roots outward at grid 2⁻⁸⁰. After applying the trigonometric errors round both endpoint pairs outward at 2⁻⁸⁰ for use in the remaining computations. Round other recorded intervals the same way only at output. A failed numerical test concerns that claim or control. The inverse theorem depends on the asymptotic expansion and strict coefficient inequalities. No fit to the actual finite rows can substitute for either.
