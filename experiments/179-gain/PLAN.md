# 179 · When does an unknown gain hide a winding?

[177](../177-ramps/) used four phase ramps at known calibration or five when a common positive intensity gain was unknown. A decoder that assumes the wrong calibration can fail. That alone does not tell us whether some other decoder could succeed on the same measurements.

**Prediction.** At n≥5 and K=floor(n/5), the exact four-ramp measurements have a genuine ambiguity under unknown common positive gain precisely when 4 divides n and K is even. Every such ambiguity has one of two alternating forms below, with turns n/2−3K/2 and n/4−3K/2. The first length is 12. Changing K to the largest odd integer ≤floor(n/5) restores exact identifiability at **every** length. Noise and finite precision are separate issues.

This question arose after trying the 177 decoder at the wrong gain. A short, unscored smoke test did that on 81 profiles across n=5,…,31 and gave 59 misreads using twice the correct calibration. That count helped prompt the new question. It is neither an ambiguity proof nor a forecast.

## An equation for indistinguishable observations

Use the normalized unit polygon v of 177 with no origin on an edge and the same τ=640/4003, A=1−2τ. Write c=A²+2τ². Use any positive integer K with 5K≤n. Set t=2πK/n, b=cos(t/2), z=cos t. Take ramps at angles 0,t,2t,3t. Shift the coordinate by their midpoint. The new ramp variable u takes values ±t/2 and ±3t/2. Call the shifted edges

    x_j = exp(3it/2) conjugate(v_j) v_{j+1}.

At each site use S=x_{j−1}+x_j, P=x_{j−1}x_j. The observed intensity before gain multiplication is

    I(u) = c + 2 Re[Aτ S exp(iu) + τ² P exp(2iu)].

Suppose another polygon has shifted edges y, with corresponding sum T and product Q. If the gains agree then [177](../177-ramps/PLAN.md#four-suffice-if-calibrated) already determines winding. Otherwise exchange the signals so we need I_X=s I_Y for one positive constant s<1. At each site their scaled difference vanishes on all four ramp angles. Every trigonometric polynomial of degree ≤2 vanishing there is proportional to

    H(u) = (cos u−b)(cos u−cos(3t/2)).

Indeed multiplying by exp(2iu) gives a polynomial of degree ≤4 with four distinct roots. The coefficients of H at harmonics 0,1,2 are z(2z+1)/2, −zb, 1/4. The first is positive. Comparing the constant and then the other coefficients gives

    S−s T = (1−s)d,       d = −[c/(Aτ)] 2b/(2z+1),
    P−s Q = (1−s)e,       e = [c/τ²]/[2z(2z+1)].

Here c/τ²=(A/τ)²+2>18, so e>3. The number r=d/(1+e) is negative and |r|<4τ/A<1.

## The two products must be real

At every site |P|=|Q|=1. The relation |s Q+(1−s)e|²=1 fixes Re Q independently of the site. Thus either both products are real everywhere, or both are nonreal everywhere.

In the nonreal case S/(1+P) and T/(1+Q) are real. For example conjugating the first ratio multiplies both numerator and denominator by 1/P. Comparing imaginary parts in the two equations shows these ratios agree since Im P=s Im Q≠0. The real parts then give the common ratio r at every site.

Consequently every shifted edge determines the next one by

    x_j = (r−x_{j−1})/(1−r x_{j−1}).

Applying this map twice gives the identity. There is no fixed point on the unit circle since that would require 1=r Re x. The same holds for y. Thus n is even, both edge lists alternate and P and Q are constant across sites.

The shifted edges multiply to exp(3itn/2)=(−1)^K. Therefore P^(n/2)=Q^(n/2)=(−1)^K, so P,Q are nth roots of unity. The points P,Q,e lie on a line. They are distinct since e>3 and s≠1. Comparing (P−e)/(Q−e) with its conjugate and canceling P−Q gives

    P+Q = e(1+PQ).

As in [178](../178-nearest/PLAN.md#only-eighth-roots-can-cause-the-loss), substitute every primitive nth root in place of exp(2πi/n) simultaneously in this identity after clearing the denominator. For each substitution P,Q stay on the unit circle, z remains a cosine and |2z(2z+1)|≤6. Thus every corresponding 1+PQ has modulus at most 12τ²/c<1. Their product over all substitutions is an integer. For example the powers of PQ run uniformly over the primitive roots of its order, giving a power of a cyclotomic polynomial evaluated at −1, up to a sign. This integer must be zero. Hence PQ=−1, because taking a power coprime to n preserves the order. Now P+Q=0 forces P=±1, contradicting the nonreal case.

## The only possible obstruction

For real products the only choice is P=1,Q=−1 and s=(e−1)/(e+1). Now S is real and T is purely imaginary. The first equation forces T=0 and S=2r. With φ=arccos r, the two shifted edge lists must alternate between

    X: exp(iφ), exp(−iφ),        Y: +1, −1.

Closure of both polygons forces 4 to divide n and K to be even. Conversely these conditions ensure closure. Undo the shift by multiplying every edge by exp(−3it/2). For K=floor(n/5) in this case n≥12, K≥2 and 5K≤n≤5K+4≤7K. Since n is divisible by four and K even, n=12 when K=2 and n≤6K when K≥4. Thus π/2≤3t/2≤3π/5.

Since π/2<φ<π, the X angles φ−3t/2 and −φ−3t/2 have principal sum 2π−3t. The Y principal sum per pair is π−3t. No edge points exactly along the negative real axis. The respective windings are n/2−3K/2 and n/4−3K/2. They differ by n/4. The two coefficient equations hold, so the measurements agree at every site and ramp despite these different turns. Each list can independently start at either member of its alternating pair. The restored polygons allow arbitrary starting phases.

For the largest odd K≤floor(n/5), the real case already failed the closure condition. This proves uniqueness of the gain and winding in this modified protocol. The result concerns winding. Different profiles can still have the same measurements at the same gain.

## How to recover the gain

Given just the four readings at one site, fit a trigonometric polynomial with constant term zero. Denote its first and second coefficients by F,G. If the unknown gain is g, the true measured polynomial has constant g c. The difference is proportional to H, so

    g Aτ S = F+g Aτ d,          g τ² P = G+g τ² e.

Use |P|=1 to obtain the quadratic

    (e²−1)g² + 2e Re(G/τ²)g + |G/τ²|² = 0.

There are at most two positive candidates. For each candidate, solve for S,P at every site. Check if the roots of x²−S x+P can consistently supply unit edges. Try both assignments of the first pair. Each further site must contain the preceding edge, and the other edge equals the sum minus that one. Check the last pair closes, the product is (−1)^K and no restored edge is −1. Any surviving assignment yields a polygon. Use principal angles as in 177. With exact readings one candidate must survive, and at the odd spacing only one can. No test of minimal probe count is intended.

## Numerical challenges and controls

These tests use floating point. The proof above concerns exact arithmetic. The choices precede the new runs.

* For n=5,…,257 check the original spacing K and largest admissible odd spacing K′. Store `controls.csv` with the order of exp(it), interpolation condition number, maximum null-polynomial residual, the bounds on e,r, and the shifted closure tests. Enumerate the rotations of the n roots independently to check the substitution bound on 2z(2z+1). Check the integer and rational inequalities behind the proof. Predict the closure test passes only at the stated lengths under K and never under K′.
* For every original spacing passing closure, build both alternating polygons, normalized to radius one, and observe one tick directly. Save `pairs.csv` with gain s, both direct windings and maximum intensity discrepancies for the four scaled readings. Predict agreement within 10⁻¹⁰ but disagreement above 10⁻⁶ at a fifth ramp 4K, at known equal gain, or using the four odd-spaced ramps with the original gains. Also include the supplementary length n=576 if admissible.
* For the same range and both spacings test the decoder on unit polygons with phases m y + cos(2y)/5 for y=2πj/n and m=−1,0,1, with common gain 7/5. In addition test both members of each constructed pair under both spacings with gains 1 and s. Save `tests.csv` with all surviving gain and winding answers. The decoder receives only intensities and known parameters. Predict a single answer on all three smooth patterns and both odd-spaced challenges. Predict two answers for each alternating signal under the original spacing.
* In the floating-point assignment check use tolerance 10⁻⁵ for root, unit, closure and near-cut tests. Count two candidate gains as distinct when separated by more than 10⁻⁵. Test gain recovery within 10⁻⁵ and require the exact rounded winding. Retain any wrong answer, unresolved case or lost candidate. Cross-check the measured data and the decoder through a separate implementation.
