# Which grid profiles keep a second input directly readable?

Experimental · [Examples](CENTERED_RANGE.md) · [Repeated roots](BINOMIAL_RANGE.md) · [Profile test](grid_range.py) · [Independent linear systems](grid_constraints.py)

**For any centered stock on a finite line grid, count the distinct roots of its weight polynomial, including complex roots and counting a repeated root only once.** Half that count times the spacing gives the exact limiting radius for recovery by one continuous scalar mean. The endpoint depends on centering. This is a model-specific linear observation theorem.

## What is being measured?

Take X=x₀+jh with weights pⱼ on j=0,…,n, spacing h>0, n≥1, positive endpoint weights and total mass one. Gaps are allowed. Choose x₀ for mean X zero. The observed coordinates are u=X+S, v=Y+bu. Assume X independent of (S,Y), |S|≤R and mean Y zero with finite first absolute moment. The joint law of S,Y is otherwise unknown.

Write P(z)=Σ pⱼzʲ and G for the greatest common divisor of P and its derivative, normalized by G(1)=1. Put A=P/G and r=degree A. The test is

| Condition | Does one continuous mean suffice? |
| --- | --- |
| 2R<rh | Yes |
| 2R>rh | No |
| 2R=rh | Yes exactly when hA′(1)−R≠0 |

If arbitrary unknown vertical bias is allowed, the endpoint always fails. A positive result gives a mean equal to b itself. A negative result applies even with arbitrary decoding after the one continuous mean.

## Why testing a linear-in-height reader suffices

Suppose a continuous kernel F allows a decoder. At fixed b any two finite allowed preparations can be mixed. Thus attainable means form an interval. If two means differed, continuity in b for those two preparations would make nearby intervals overlap. Hence all finite preparations at b give the same value B(b), injective in b. Exactly as in the [two-height argument](CENTERED_RANGE.md), testing mixtures with opposite signs of Y gives

    mean over X of F(t+X,y+b(t+X)) = B(b)+cᵦ y

for every |t|≤R and real y. With arbitrary bias cᵦ=0. Integrate against an even smooth compactly supported probability density ρ(y). After a vertical change of variables all derivatives in b fall on the density, so B is smooth. Choose b₀ where B′ is nonzero. Then

    f(u) = −∫ F(u,y+b₀u)ρ′(y)dy / B′(b₀)

is continuous. Integrating the displayed mean against −ρ′ gives mean f(t+X)=C independent of t. Differentiating the smoothed identity in b gives mean (t+X)f(t+X)=1. Conversely these two equations make the mean of v f(u) equal b. When arbitrary bias is allowed, require C=0.

## Eliminate the unknown function on a chain of offsets

In the following polynomials let z act by shifting t by h. Set Q=x₀P+hzP′, and write g(t)=f(t+x₀). The equations become

    P g = C,       Q g = 1−Ct.

Since P(0)>0 the common divisor of P and Q is G up to normalization. Apply A to the second equation and Q/G to the first. They agree on the left. On the right Q(1)=0 by centering and A(1)=1. This forces

    1 = C(t+hA′(1))

whenever t through t+rh fit inside the allowed interval. More than one starting point makes this impossible. At equality t=−R is the sole starting point, giving the stated condition.

To prove sufficiency, take k successive offsets spaced h. A dependence of their 2k equations would be a polynomial identity UP+VQ=0 with U,V of degree below k. Coprimality after division by G makes every such pair a multiple of (Q/G,−A). For k≤r there are no dependencies and the system is solvable with arbitrary right sides. For k=r+1 there is just the compatibility condition above. Choose one C throughout.

It remains to make one continuous function. Solve on the chains of offsets congruent to the two endpoints modulo h, just once if they coincide. Each solution assigns f at all the grid-shifted positions it uses. The two distinct classes have no shared positions. Interpolate linearly between consecutive assigned positions, with constant continuation at the ends. Between consecutive offset nodes each translated argument moves between consecutive positions of its own grid interval. Indeed any intervening position would translate back to another offset congruent to an endpoint. Both linear equations then hold by interpolation since the right sides are affine in t. For R=0 the single offset already suffices.

## Why these constants?

For the [three-position stock](ONE_STOCK.md), P=(2+z+z³)/4 and h=1/2. Its three roots are distinct, giving R=3/4 and hA′(1)−R=−1/4. For n fair steps A=(1+z)/2 and h=1 irrespective of n. Inserting zero-weight positions by subdividing every grid cell into m replaces P(z) by P(zᵐ). Its distinct root count multiplies by m since there is no zero root, compensating for the smaller spacing. Rescaling physical lengths changes the radius proportionally.

The verifier checks 68 regriddings. The audit tests consistency directly on 3,156 rational systems, including missing interior positions, repeated roots and both bias conventions. The construction may have large coefficients. It does not bound sensitivity or assert that one observation of an arbitrary continuous density has the same criterion.
