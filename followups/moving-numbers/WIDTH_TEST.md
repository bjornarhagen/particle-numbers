# The width test for any bounded horizontal stock

Experimental proof · [Asymmetric example](width_test.py) · [Exact copies](width_copies.py) · [Continuous example](TILTED_PROBES.md) · [Sampling rates](CLOUD_RATES.md)

**If the possible drift spans less distance than the original cloud, the whole observed distribution always identifies the hidden multiplier.** With arbitrary vertical bias the boundary is exact. This covers spikes, gaps, skewed profiles and densities that vanish smoothly at both edges.

Let X have known compact support with endpoints l<r. It is independent of an arbitrary pair (S,Y), |S|≤R. Observe u=X+S, v=Y+bu. We seek the real slope b. For integrable centered X,Y the ordinary mean of v is b times the mean shift, so it may say nothing. This test allows biased heights and assumes access to the entire joint law.

## Failure when 2R≥r−l

Draw an independent copy X′ and set c=(l+r)/2. For b=0 use stock X, shift X′−c and height X′. For b=1 use stock X′, shift X−c and height c−X. Each disturbance is independent of its own stock. Both give exactly (X+X′−c,X′). If X is centered and c=0 both heights are centered as well. With asymmetric endpoints a requirement of centered heights can change the boundary.

## A shorter disturbance must leave a trace

Write P(z)=E exp(zX) and Q(z)=E exp(zS), both entire. For 2R<r−l we claim that P has a zero ζ of order m for which at least one derivative of Q of order 0 through m−1 is nonzero. A transform zero is a calibration where a weighted average cancels. The order counts how many consecutive averages with extra powers cancel.

Suppose otherwise. Then Q/P is entire. On circles of radius T avoiding zeros of P, [Jensen's formula](https://www.math.ucsd.edu/~jmckerna/Teaching/14-15/Winter/220B/l_5.pdf#page=1) and P(0)=1 give a nonnegative average of log|P|. The mean of its negative part is bounded by the mean of its positive part, at most T max(|l|,|r|). Thus the circular mean of log⁺|Q/P| is O(T). The Poisson majorant bounds the same quantity throughout the disk of radius T/2 by three times this mean. Choosing T between twice and three times any large radius gives an exponential growth bound.

Set J(z)=exp(cz) Q(z)/P(z). It has at most exponential growth. On both real rays |J(x)|≤C exp(−δ|x|) for any 0<δ<(r−l)/2−R. For x>0 the denominator is at least Pr(X>r−ε) exp((r−ε)x), and the lower endpoint works for x<0. Choose ε sufficiently small.

Apply the [Phragmén–Lindelöf principle](https://people.math.osu.edu/costin.9/pages/p117.pdf#page=31) on each quadrant to obtain

    |J(x+iy)| ≤ C exp(−δ|x|+D|y|)

for sufficiently large D. In the first quadrant multiply J by exp((δ+iD)z) to bound both axes. Rotate the quadrant so its bisector is the positive real axis in coordinate w. A further factor exp(−ε w^(3/2)) damps the outer arc uniformly. The maximum principle followed by ε decreasing to zero gives the bound. Reverse signs for the other quadrants.

The integral ∫ J(x) exp(iωx) dx is analytic for |Im ω|<δ. For real ω>D shift the contour upward to height y. The vertical ends vanish by exponential decay and the modulus is bounded by a constant times exp((D−ω)y). Thus the integral vanishes on a ray and hence on the real line. Fourier uniqueness contradicts J(0)=1. This proves the claim.

## Read the trace

For a candidate a and real t the measured law supplies

    Fₐ(z)=E exp(zu+it(v−au))
         =P(z+it(b−a)) E exp(zS+it(Y+(b−a)S)).

If a were correct, Fₐ would have every zero of P with at least its multiplicity. If a≠b the first factor is nonzero at the witness ζ for small nonzero t by isolation of zeros. Thus the second factor would have to vanish there through derivative m−1. Sending t to zero gives exactly the derivatives of Q, a contradiction by bounded convergence. This uses no moment bound on Y.

The probability laws on [−R,R] form a weakly compact set. Each witness condition is open there, since S is bounded. Take a finite subcover. The maximum modulus among the selected derivatives then has a strictly positive minimum over the laws. This gives finitely many calibration points for a fixed stock and radius. It gives neither an efficient search nor a uniform noise margin over different stocks. The [sampling study](CLOUD_RATES.md) adds a moment bound and prices the information.
