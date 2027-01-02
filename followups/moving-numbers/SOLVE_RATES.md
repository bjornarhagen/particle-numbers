# Can the experiment measure its own rates?

Experimental · [Product-counting convention](OUTCOME_CLOCK.md) · [Why the detector matters](COARSE_READER.md) · [Verifier](solve_rates.py) · [Control](contrast_check.py)

**Three related preparations estimate the common clock scale and the contrast between commuting and noncommuting pairs. A fourth tests whether two kinds of noncommuting pairs actually share that contrast.** All observations here use exact initial slopes and curvatures of the first-drop survival probability.

Give commuting contacts rate κ. Give AB and AC rate κ(1+s), and BC rate κ(1+t), with κ>0 and s,t>−1. Use both orders fairly. The distinct-product rule predicts s=t=1. Requiring s=t is a hypothesis we can test instead of embedding it in the inference.

## Three preparations

Let Y=X+B+C. Prepare Y, Y+I and Y+2I. Use W,L,H,i,a,b,c for Y, so H≥2. Index these trials by j=0,1,2. Let the raw slope magnitude be Dⱼ. One extra I can meet every particle already present at rate κ, so

    κ = D₂−2D₁+D₀.

Set dⱼ=Dⱼ/κ and Qⱼ=dⱼ²−Sⱼ″(0)/κ². Then N=d₁−d₀, H=W−N, L=2N−W. The hidden rate R is the same across these samples. A hidden encounter adds one I and A while reducing H by one. Hence, in the original time units divided by the common rate,

    d₀ = L(L−1)/2 + H(L+sa)
    R = H(H−1)/2 + tbc
    Qⱼ = (g+j)R,   g = W−1−sa+s(H−1).

Therefore R=Q₁−Q₀>0, g=Q₀/R and p=sa follows from d₀. Recover s=(g−W+1+p)/(H−1). When s≠0 we also know a=p/s. If the two contrasts are assumed equal, this already recovers bc for s≠0. The unused difference Q₂−Q₁ must also equal R.

## Challenge the assumption

Add another B+C to Y for the fourth experiment. Its hidden increment is g*=g+4+2s. If this is zero, include one I as well so the increment becomes one. This is an adaptive choice based only on earlier observations. Divide the fourth Q by its actual increment to get R*. Since the product of the two heavy counts grows by H+1,

    t = (R*−R−2H−1)/(H+1).

When t≠0 solve for bc. The original product of heavy counts is bc−(H−1). The original total is H−2. These give the unordered split.

If s=0, first-loss observations do not depend on the I/A split. If t=0, even the whole weight history cannot distinguish B from C counts at fixed H because the transition law of (i,a,H) closes. The method assumes the same κ,s,t throughout. A separate unknown drift in every preparation invalidates the calibration.

The programs check 1,296 packet and rate combinations and 360 extra aggregate cases, four needing the shifted fourth test. The explicit input 13A at s=2,t=1 is also checked at the exceptional setting. This prices preparation types only. No uniform precision guarantee follows.
