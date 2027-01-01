# One direct reading of a uniform cloud

Experimental · [Phase comparison](SMOOTH_PHASE.md) · [Exact integrals](uniform_window.py) · [Direct sampling](window_check.py) · [Smooth version](FLAT_STOCK.md)

**One weighted mean can return the hidden input for every shift radius R below one. The necessary sensitivity diverges as R approaches one.** On this stock a different observer doubles the guaranteed radius of the sine ratio. It has a different noise cost.

## The common interval

Let X be uniform on [−1,1], independent of arbitrary (S,Y) with |S|≤R and finite mean absolute Y. Observe u=X+S, v=Y+bu. Each shifted interval contains [−d,d] where d=1−R. On this overlap the density is always 1/2. A reading mean v f(u) equals b for every such preparation if

    f vanishes off [−d,d],
    ∫ f(u) du = 0,       ∫ u f(u) du = 2.

For example, take f(u)=2 sign(u)/d² inside the overlap and zero elsewhere. Conditional on any shift and height this deletes the height term and preserves the slope. This reading makes no use of b or of the realized drift.

The support restriction is also necessary up to changes on null sets within the accessible region. Test deterministic S=t and arbitrary constant Y. The two required integrals on [t−1,t+1] are zero and two. Differentiation with respect to t gives, almost everywhere,

    f(t+1)=f(t−1),    (t+1)f(t+1)=(t−1)f(t−1).

This forces both boundary values to vanish. As t sweeps [−R,R], all that remains inside the observed domain is the common interval. At R≥1 there is no positive-length overlap. In fact two independent copies X,X′ give the identical pair (X+X′,X′) at b=0 using shift X′ and height X′, or at b=1 using base X′, shift X and height −X. Even the whole distribution fails then.

## Minimal gain and position sensitivity

The smallest essential upper bound on |f| is 2/d² by integrating |u|. The discontinuous sign example attains it. Continuous functions can approach this bound. It also limits general direct means with uniform vertical Lipschitz constant. Average any proposed kernel F(u,v) over a smooth compactly supported vertical displacement. This preserves exact recovery since Y is arbitrary. Differentiate the resulting identity in height and b at zero. The vertical derivative f(u) now satisfies the two integral constraints and is bounded by the original vertical Lipschitz constant.

For 0<R<1 take continuous weights with slope bounded by L and magnitude by C. Odd symmetrization preserves the desired moment without increasing either bound. On [0,d] the largest possible odd profile is the clipped tent

    f(u) = min(Lu,L(d−u),C).

Let p=min(C,Ld/2). Its reading at b=1 is d p(d−p/L)/2 by symmetry of the tent. A feasible reader exists exactly if this is at least one, since we can scale down any excess. In particular the least possible slope is 8/d³. At R=3/4 the gain infimum is 32 and the smallest slope is 512. The two optima do not have to occur in the same device. The slope is a bound on the weight, so errors in u are also multiplied by |v| when reading v f(u).

The exact test integrates 432 settings, including three different tradeoffs. A separate midpoint rule samples the original density. For a sensor built for R=3/4 an actual shift of 7/8 can return two when the true slope is zero and the vertical bias is one. This failure uses a shift outside the stated region.
