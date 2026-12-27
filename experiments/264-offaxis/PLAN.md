# 264 · What if the three measured axes span space and skip the target?

Keep the [261 model](../261-outcomes/PLAN.md#five-probabilities-and-the-winding). A pure d orbital is a complex trace-free quadratic form on the sphere. An observer knows all five probabilities for angular momentum along each of three fixed axes. We ask whether the phase winds on one specified great circle, assumed free of zeros. Its normal, the target, is distinct from each measured axis up to sign.

We predict that **every linearly independent triple admits an ambiguity**. One normalized state has two turns in magnitude, the other has zero. Compare even the exceptional geometries. Study 261 treats triples including the target. Coplanar measurements with the target omitted are separate. These are statements about exact probabilities for identical preparations. Adaptive choices and finite sample errors are outside the test.

This plan builds on the tilted construction and one explicit successful search from 261, and an independent suggestion to test the signs along two lines. No new cases were scored to set these predictions.

## A two-line test

On the target plane take any real basis u,v. Write the field as

    A X² + 2 C XY + B Y²    at Xu+Yv,      [a,b]=Im(conj(a)b).

In orthonormal coordinates [261](../261-outcomes/) uses the discriminant

    Δ = [A,C][C,B] − [A,B]²/4.

Indeed r₀=(A+B)/2, p=(A−B)/2 and q=C in that formula. A change of basis multiplies Δ by the fourth power of the determinant. This follows by direct expansion, or by checking shears, scalings and interchange of axes. Its sign therefore still gives two turns in magnitude when positive and none when negative. Either strict sign excludes a zero.

Suppose the imaginary part has two distinct real zero lines. Use these as basis vectors, so A and B are real and Im C≠0. Then Δ=−AB(Im C)². **Opposite signs** of the real values mean two turns, equal strict signs mean none. A common phase rotation interchanges real and imaginary parts up to sign.

## Select a pair of axes

The unit target has at least two nonzero coefficients when expressed in the measured basis. Omitting a measured axis with nonzero coefficient leaves a plane that misses the target. At most one of the three such planes can have its normal parallel to the target. Choose a plane missing the target and with normal distinct from it. Put that plane in yz coordinates. The omitted measured direction is now d=(s,0,c), s>0, c≥0, s²+c²=1. Here z is along its projection onto the plane when c>0. Write the target as (x,y,z) and spatial coordinates as (X,Y,Z). Then x≠0 and y,z are not both zero.

As in [261](../261-outcomes/PLAN.md#a-tilted-target) compare f and

    f′(X,Y,Z)=conj f(−X,Y,Z).

On all normals in the yz plane their five readings agree. Reflection and conjugation each reverse the sign of the azimuthal frequency. Winding magnitude of f′ on the target equals that of f on the reflected target. The states have identical sphere norms, so comparison before normalization suffices.

### Most targets

When yz≠0 and z²≠1/2, use

    f_σ=2XY + σ λ (Z²−X²) + i(X²−Y²),    σ=±1.

The same reflection rule up to an overall minus relates these at every axis in the yz or xz plane, using the appropriate reflection. This includes d. At the two imaginary zero lines take X=1, Y=η=±1. The real values are

    2η+σ λ b_η,      b_η=(x+ηy)²/z²−1.

The absolute values of b₊ and b₋ differ because both xy and x²+y²−z² are nonzero. Take λ=4/(|b₊|+|b₋|). Only the larger term |λ b_η| exceeds two, so changing σ reverses just one sign. If c=0 choose coordinates in yz so that yz≠0 and z²≠1/2. This settles c=0 completely.

## The other targets

Assume c>0. Set

    p=c², U=sc, δ=2p−1, h=H+iK, H>0,
    a=(5p−2)/(3p²),    b=(4p−1)/(3p²),    g=(1−p)/(3p²).

For real λ,ε use f with the following symmetric trace-free matrix M. Write l=λ(1+iK/H).

    M₁₁=p l+i ε U a,         M₂₂=−δ l−i ε U b,
    M₃₃=−(1−p)l+i ε U g,     M₁₂=−δ λ/(cH)+i ε s h,
    M₁₃=1,                   M₂₃=c h.

The probability matches on d follow directly from [the tilted calculation](../261-outcomes/PLAN.md#a-tilted-target). For ε=1 substitute X=δλ/U there. At δ=0 use λ=0. For ε≠0 first use λ/ε and then multiply the four entries 11,22,33,12 by ε. Each squared-amplitude difference compared on d and reflected d is a cross term between these four entries and the last two, since a half turn around Z changes just the last two signs. Thus the equality persists, also at ε=0 by continuity.

### Targets with y≠0 and either z=0 or z²=1/2

Choose λ=K=0, ε=1. The real part is 2Z(X+cH Y). For H sufficiently large, the first zero line on the target has representative (1,t,0), t=−x/y. The imaginary value is

    U(a−b t²)+2sHt.

Its sign reverses under x↦−x. When z=0 the other line has representative (0,0,1) with positive imaginary value U g. When z²=1/2 the other representative is

    (−cH,1,(cHx−y)/z).

The coefficient of H² in its imaginary value is

    U[(1−p)x²/z²−(p+2)]/(3p)<0

since x²<z². This sign survives reflection. The first and second lines are distinct for large H, so the two-line test separates the answers.

### Targets with y=0

Take u=(0,1,0), v=(w,0,−1), w=z/x≠0. Reflection changes w to −w. Then

    A=M₂₂,     C=w M₁₂−c h,     B=w² M₁₁−2w+M₃₃.

If p≠1/4 set λ=0, H=K=1/c. Then A=−i ε U b, C=−1−i+O(ε), B=−2w+O(ε). Thus

    Δ=2 ε U b w + O(ε²).

The leading term has opposite signs on the two targets as ε tends to zero through positive values.

If p=1/4 set H=1, K=0, ε=1. Now b=0. At λ=0 one has

    A=0,   C=−c+i s w,   B=−2w+4i U(1−w²),   [C,B]=s(3w²−1).

Taking λ small positive gives A=λ/2 and [A,C]=λsw/2. Thus

    Δ=λs²w(3w²−1)/2+O(λ²).

The sole exception is w²=1/3. Then the target is d or its reflection up to overall sign. The first is excluded. For the second, 261 already makes opposite winding magnitudes on d and its reflection at p=1/4. With ε=1, H=3, K=−57/64 and λ=−2U, the [exact values on d](../261-outcomes/sectors.csv) in an orthonormal frame were 54216161/4294967296 and −125090335/4294967296. Reflection exchanges the answers.

## Exact challenges

Use two independent implementations with rational arithmetic. No staged inputs. On the first pair of fields use ordinary spatial coordinates. On the tilted family use Z=U ζ, divide the field by U, represent spatial points in X,Y,ζ coordinates, and use the Euclidean metric diag(1,1,U²) there. This makes the field matrix rational for rational p, ε, h₀=cH, k₀=cK and L=λ/U. Put j=L(1+i k₀/h₀). The entries become

    11=p j+i ε a,    22=−δ j−i ε b,   33=U²[−(1−p)j+i ε g],
    12=−δ L/h₀+i ε(h₀+i k₀)/p,        13=1,   23=h₀+i k₀.

Test the five squared-amplitude matches before common normalization at the y and z axes, the direction (0,3,4) in the current spatial coordinates, and d. In the scaled coordinates d is proportional to (1−p,0,1). With an orthogonal frame of rational vectors of squared lengths E,V,N, test the middle outcome and the sum and signed split of each outer pair. Multiplying each split by √(EV) gives a rational number. Use [261](../261-outcomes/PLAN.md#five-probabilities-and-the-winding) for the weights.

Specify targets by plane equations xX+yY+rζ=0 in the scaled coordinates or xX+yY+rZ=0 in ordinary coordinates. Use basis (−y,x,0),(−r,0,x) in the current coordinates to report Δ for the actual two fields. Predict opposite strict signs and equal outcomes throughout.

1. In ordinary coordinates use d along (3,0,4) and along (1,0,0). For each take targets proportional to (1,2,1), (1,2,2), (1,2,3), (3,4,1), (1,−1,1), (2,−1,−4). Use the displayed positive λ. As a control take λ/4 and predict both turn.
   Separately try that same two-plane formula on (3,4,5) with both d. Predict at least one zero on the target at the displayed λ, so the formula needs a separate branch.
2. In the scaled coordinates use p=1/17,1/5,1/4,1/3,1/2,4/5,16/17. For y≠0 use (3,4,0) at every p. Also test z²=1/2 at every p except 1/4. Use (3,4,5U) where U is rational and (1,1,2/3) for p=1/3. Start h₀ at one and double it. Predict success by 20 doublings. As a control drop both 13 and 23 entries. Both fields now have constant phase up to sign, so both Δ must be zero.
3. At the same seven p test y=0 on (1,0,r), r/p=−2,−1,−1/2,1/2,2. For p≠1/4 halve ε starting at one. For p=1/4 halve L starting at one except at r=−p. There use the explicit last case with h₀=3/2, k₀=−57/128 and L=−2. Predict at most 20 halvings. As controls set ε or L to zero in the respective searches, predicting zero discriminants. For the explicit last case set k₀=0 only, predicting that both states turn.

Save the comparisons and search lengths in `cases.csv`, with `controls.csv` for the negative tests. Stop each search on the first strict opposite signs. Record misses even if the predictions cannot all be met. A failed finite cap withdraws that forecast. Failure of a required normalization, probability match, sign argument or coverage of a geometry withdraws the dependent universal claim. The sharp count for arbitrary fixed axes also requires the coplanar case.
