# How many sites must an observer watch?

Experimental · [Packed launch](METER.md) · [Weight constructor](two_sites.py) · [Exact elimination](span.py) · [Cycle check](cycles.py)

**Three neighboring position histories suffice for arbitrary nonnegative input counts. No two fixed sites do.** If there is a known upper limit K on each input, two sites can suffice when spread far enough apart. Their minimum separation for the product is the smallest integer at least (K+1)/2.

This is a claim about **linear measurements of positions** in the packed experiment. The observer can use any fixed weights over time, with a separate schedule for each answer. It cannot multiply samples, apply a threshold or select the times in response to the data. The launch distance and observation window may grow with capacity. We measure the undisturbed part of the path, so we cannot exploit reflections from a boundary.

## The smallest failure

Take the central sites 0 and 1. In the [position formula](METER.md), add their histories for the two launches (2,0) and (0,2). At every tick, the result is exactly their history for (1,1). A linear product reader would have to add 0 and 0 and get 1. An affine offset cannot help because the empty launch gives the zero history and must give zero. This also rules out a linear sum reader on those two positions.

One extra site, −1, gives the reference gap. Summing its difference from site 0 gives the ordinary sum in normalized units. The time sum of (x₁−2x₀+x₋₁)/2 gives the product. This is why a third site can outperform an arbitrarily long record of the central pair.

## A sharp limit for two sites

Take the left site −p and the right site 1+q for nonnegative integers p,q. Let the fronts start at distances greater than max(p,q). Use the same normalized positions and contact-relative time t as in the packed formula. Set

    P = 2p+1,    Q = 2q+1,    g = gcd(P,Q).

For either operation, an exact linear measurement on the entire square 0 ≤ a,b ≤ K exists if and only if

    K ≤ P+Q−g.

Here are several examples.

| Sites | Separation | Largest K |
|---|---:|---:|
| 0 and 1 | 1 | 1 |
| 0 and 2 | 2 | 3 |
| −1 and 2 | 3 | 3 |
| 0 and 3 | 3 | 5 |
| −1 and 3 | 4 | 7 |

Equal separation can give different capacities. Moving both sensors equally far from the center need not be the best use of distance.

## Derive the conditions on the weights

Write [z]₊ for max(0,z). Let α and β be the coefficients applied to the left and right positions, respectively. Define two functions by

    A(n) = Σₜ αₜ [t−p−n]₊
    B(n) = Σₜ βₜ [t−q−n]₊.

A clipped ramp C(s,a) is [s]₊−[s−a]₊. Expanding the two positions with this identity gives the complete measurement Y(a,b), where N=a+b,

    Y = −A(−P) + A(a−P) + A(a) − A(N)
        +B(−Q) − B(b−Q) − B(b) + B(N).

Put uₙ=A(n)−A(n−1), vₙ=B(n)−B(n−1) and dₙ=vₙ−uₙ. The two axes of the square (one empty input) require, for n=1 through K,

    u(n−P) + v(n) = λ
    v(n−Q) + u(n) = −λ

Here λ is 0 for product and 1 for sum. Take a difference in a and then in b. Only B(N)−A(N) survives. The desired mixed difference is μ, with μ=1 for product and μ=0 for sum. Thus dₙ=μn+c for n=1 through 2K. These conditions also suffice because the two axes and all mixed differences determine the whole table.

For clarity, on positive indices set wₙ=uₙ+vₙ. Eliminating d gives

    w(n)+w(n−P) = 2λ−μP       for n>P
    w(n)+w(n−Q) = −2λ+μQ      for n>Q,

with n at most K. The constant c cancels.

## When the equations clash

Draw the integers 1 through K. Connect each two vertices at distance P with one type of edge and each two at distance Q with another. Keep both edges when P=Q. On an edge the sum of the two vertex values must be the displayed constant.

Write r=P/g, s=Q/g and L=r+s. Both r and s are odd. In each residue class modulo g, the first L possible vertices form an even cycle. In indices k=0 through L−1 the successor is k+r modulo L. This traverses every vertex because r and L are coprime. The first s starting indices use a forward P edge and the last r use a backward Q edge. These are all edges inside those L vertices.

If K≥P+Q−g+1, the vertices 1+gk give a complete such cycle. Add the edge equations weighted by (−1)ᵏ. Every vertex cancels because the successor has opposite parity. The right sides sum to 4λ−μ(P+Q), which is nonzero for either operation. This proves impossibility. For P=Q the cycle consists of two parallel edges.

For K≤P+Q−g, every residue class omits at least one vertex of its cycle, so the graph has no cycle. Choose one value in each connected component and propagate along edges. For integer weights put c=0 and choose each root wₙ congruent to μn modulo two. The edge equations preserve that parity. Recover u=(w−d)/2 and v=(w+d)/2. The nonpositive indices needed in the two axis equations can be filled separately, since each occurs only once. Extend through index 2K by setting uₙ=0 and vₙ=μn above K. Set further values to zero.

Finally, the weights α at tick p+n and β at tick q+n are respectively u(n+1)−u(n) and v(n+1)−v(n). Telescoping recovers the desired differences. Only n from 1−P for u or 1−Q for v through 2K is needed. The earliest relative times are −p and −q. The constructor uses this scheme directly in u,v, without fitting the weights to observed answers.

## Why the stated distance is minimal for multiplication

If both observed sites lie to the left of the central edge, any linear output has form f(a)+g(a+b) by the position formula. For K≥2 this cannot give ab. Its difference between (1,1) and (0,2) must equal the difference between (1,0) and (0,1). The product gives one for the former and zero for the latter. Reflection rules out the right side too.

For straddling sites at distance d=p+q+1, we have P+Q=2d and g≥1. Thus K≤2d−1 is necessary. Sites 0 and d have P=1 so the bound is attained. The smallest positive separation is consequently the ceiling of (K+1)/2 for K≥1. Any given pair eventually fails as K grows, while a fixed third site removes the limit.

## Checks and costs

[Exact integer elimination](span.py) checks the span of all sampled position columns for p,q from zero through three and capacities one through nine. [A separate cycle test](cycles.py) checks 256 pairs of odd lengths. [The constructor](two_sites.py) checks 4,180 schedules or contradictions and applies computed weights to 301 launches with actual free ends. [The central identity](central.py) tests the small failure and the three-site repair.

The position schedules assume exact synchronized samples, zero reference positions and the supplied scale. Increasing distance can lengthen the preparation and increase the size of the weights. This is a tradeoff within the specified family of linear measurements. It does not bound all possible detectors, other preparations or nonlinear decoding.
