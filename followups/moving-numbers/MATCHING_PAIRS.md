# How to hide the first several vertical moments

Experimental proof · [Upper bound](CLOUD_RATES.md) · [Rational identities](matching_pairs.py) · [Direct distributions](positive_clouds.py)

**Ordinary positive preparations can make two slopes agree through vertical degree 2k−2, even with every horizontal weighting available.** At the same time their whole distributions become so close that the sampling exponents in the [staircase](CLOUD_RATES.md) cannot be improved uniformly.

Let X be the sum of n independent copies of a centered seed Z with support endpoints −1 and 1. Keep X independent of (S,Y), |S|≤R, E|v|≤M, u=X+S, v=Y+bu. Here k−1≤R<k≤n and p=2k−1. The lower construction needs no simplicity of transform zeros. It permits unbounded Y with finite moments of every order.

## A cancellation with signs

Write μ_b for the joint law of (Z,bZ). Treat multiplication of measures as convolution, adding independent vectors. Use formal variables x,y, D=n+k−1 and the 2k nodes

    J={0,…,k−1} ∪ {n,…,D},     wⱼ=1/∏ (j−l) over l in J other than j.

Lagrange interpolation of powers gives Σ wⱼ jʳ=0 for r<p and one for r=p by comparing leading coefficients. We have w_(D−j)=−wⱼ. The sum C over j≥n of wⱼ is nonzero. Indeed for j≥n use

    1/[j(j−1)⋯(j−k+1)] = ∫₀¹ t^(j−k) (1−t)^(k−1) dt / (k−1)!.

The remaining denominators for j=n+i contribute (−1)^(k−1−i)/[i!(k−1−i)!]. Summing gives C=(−1)^(k−1) times the integral of t^(n−k)(1−t)^(2k−2) divided by (k−1)!².

Set L(x,y)=Σ over j≥n of (wⱼ/C) x^(j−n)y^(D−j). This has degree k−1 and L(1,1)=1. Then

    xⁿ L(x,y) − yⁿ L(y,x) = Σ over J of (wⱼ/C) xʲ y^(D−j).

The right side is divisible by (x−y)ᵖ. Expand at x=y and use the cancellation on falling factorials. Its order is exactly p.

## Turn the signed prescription into two physical probability laws

Take V living on the vertical axis with density w(v)=sech(v/σ)/(πσ). For slope b use the law L(μ_b,μ₀)V for (S,H), then set Y=H−bS. For slope zero use L(μ₀,μ_b)V and Y=H. Each term uses k−1 independent seeds, so all the terms share the same horizontal sum when coupled using those seeds.

To check positivity, fix those seed values. The vertical translates move by at most (k−1)|b|. Since |(log w)′|≤1/σ, the conditional signed density divided by w differs from one by at most

    (Σ over j≥n of |wⱼ/C|) [exp((k−1)|b|/σ)−1].

Take |b| small enough to make this less than 1/2. Each conditional sum integrates to one. Thus the **combined laws are positive**, with |S|≤k−1. Every summand has zero horizontal and vertical mean. Choose σ small, then b small, to respect any fixed M>0. In this argument the intermediate signed expressions are algebraic identities. One never draws a negative probability.

## Put a limit on all estimators

The two outputs are μ_bⁿ L(μ_b,μ₀)V and μ₀ⁿ L(μ₀,μ_b)V. After averaging over seeds their difference factors through (μ_b−μ₀)ᵖ. Expand the remaining homogeneous polynomial into monomials. In each resulting term use D independent seeds. All contributions have the same horizontal sum. The p difference factors act as p finite differences in height of steps at most |b|. They kill every vertical polynomial of degree below p, including after multiplication by any bounded function of u.

Integrating a translated pth derivative bounds the absolute density difference by a constant times |b|ᵖ relative to the product of the horizontal sum law and w(v) dv. Indeed w⁽ᵖ⁾/w is bounded by the recurrence from differentiating sech and tanh, and total translation is at most D|b|. The zero-slope law dominates half the same product by positivity. Hence total variation is O(|b|ᵖ) and chi-square divergence against that law is O(|b|^(2p)).

For N independent observations the chi-square divergence is at most (1+C₁|b|^(2p))ᴺ−1 by multiplying the likelihood ratios. Take b a sufficiently small positive constant times N^(−1/(2p)). Cauchy–Schwarz bounds total variation by half the square root of that divergence, at most 1/2. On the common mass the two absolute errors sum to at least b. At least one expected error is therefore ≥b/4. This proves the matching order. The same pair gives the total variation lower order by choosing b proportional to τ^(1/p).

The independent check expands small finite laws at every horizontal position before the common vertical smoothing. The first differing vertical degree is three or five in the tested cases. The lower bound makes no assertion under a fixed height cap.
