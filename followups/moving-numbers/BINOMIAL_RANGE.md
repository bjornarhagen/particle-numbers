# Repeated cancellations separate one reading from the whole cloud

Experimental · [Three-position case](CENTERED_RANGE.md) · [General grid rule](GRID_RANGE.md) · [Moment test](binomial_range.py) · [Collisions](binomial_collision.py)

**Increasing the stock from one fair step to n fair steps leaves the range of one direct reading unchanged, while the range of the full joint distribution grows by a factor n.** The physical width of the stock also grows by n. Rescaling to fixed width shrinks the direct range instead. This is an information comparison, not a computational advantage.

Let X be the sum of n independent fair choices of ±1/2. Take u=X+S and v=Y+bu as in the [centered shift model](CENTERED_RANGE.md), with X independent of (S,Y), |S|≤R, mean Y zero and finite mean absolute Y.

## One fixed average

For R<1/2, the unit-spaced horizontal bands are disjoint. The weight f(u)=4X/n on each band, interpolated in the gaps, gives mean f(u)v=b since X has variance n/4. For R≥1/2 even one continuous mean followed by decoding cannot work universally. The [grid criterion](GRID_RANGE.md) gives this because ((1+z)/2)ⁿ has only one distinct root and the endpoint condition vanishes.

## The full distribution

For R<n/2 consider the observable

    H(ξ,η) = mean exp(i[(π+ξ)u+ηv])
           = [−sin((ξ+bη)/2)]ⁿ mean exp(i[(π+ξ+bη)S+ηY]).

Close to zero, for sufficiently small nonzero η, the unique nearby zero in ξ of multiplicity at least n is ξ=−bη. Thus the slope of a line of zeros determines b exactly. This is a statement about information in the whole distribution. Finding high-order zeros from samples can be unstable.

To prove uniqueness, the second factor at η=0 cannot vanish through order n−1 at ξ=0. Otherwise every mean Sʲ exp(iπS), 0≤j<n, would vanish. Multiply sin(π(S+n/2)) by the polynomial with roots j−n/2 for j=1,…,n−1. The product has fixed sign in the open interval (−n/2,n/2), changing sign in both factors at every interior root. Its mean would be zero by the vanished moments. That forces all mass onto the interior roots. Polynomial interpolation there contradicts the same vanishing moments and total mass one. For n=1 there are no interior roots.

Since S is bounded, some ξ derivative of order less than n of the second factor stays nonzero in a neighborhood by continuity. No other zero in that neighborhood can have multiplicity n. This argument uses no high moments of Y.

At R=n/2 choose independent copies X and X′. The two worlds with (base,shift,height,b) equal to (X,X′,X′,0) and (X′,X,−X,1) both give (X+X′,X′). Both heights are centered. The full-distribution range is therefore sharp.

## A finite test when extra moments exist

If Y has finite absolute moment of order 2n−1, take the first nonzero homogeneous Taylor term of H at zero. It has (ξ+bη)ⁿ as a factor, and the other factor has degree below n by the preceding argument. The direction is uniquely identified by its multiplicity. The coefficients come from complex weighted moments of u and v. There are at most n(3n+1)/2 such coefficients at degrees n through 2n−1. This assumes exact arithmetic and counts each complex value once.

The test makes S the sum of n−1 fair steps and takes Y=−2S. The first nonzero degree is exactly 2n−1 and the polynomial is proportional to (ξ+bη)ⁿ(ξ+(b−2)η)ⁿ⁻¹. The verifier uses integer coefficients through n=9. The independent check compares whole weighted clouds at the collision through n=15. Repetition of the frequency cancellation is built into the preparation.
