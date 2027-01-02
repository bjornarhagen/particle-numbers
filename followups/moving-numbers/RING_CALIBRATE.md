# What can the ring calibrate for itself?

Experimental · [Ring rules](RING_WALK.md) · [Packet calculation](RING_PACKET.md) · [Verifier](ring_calibrate.py) · [Control](ring_calibration_check.py)

**The first three orders of terminal weight data determine the site count n≥2, common reaction rate κ and hop rate α**, for any packet of at least two particles under the stated model. No reference packet or particle counter is needed. This takes exact distributions at known times and independent uniform launches. It does not calibrate the direction bias. These formulas even hold for unbiased walks. A single particle never changes weight and cannot calibrate anything.

Let M(t) be mean weight **lost** and R(t) the probability of losing at least two units. Subscripts are derivatives at zero. Let L,H be the initial light and heavy totals, W=L+2H, N=L+H, d=L(W−1)/2, B=binom(H,2), p=κ/n. For counts l,h use d(l,h)=l(l+2h−1)/2 and B(h)=binom(h,2).

## Counts and reaction rate

    M₁ = pd
    M₂ = p²[B(3n+W−4) − d(n+N−2)]
    R₂ = p² d (L−1)(W−2)/2.

If M₁>0 and W>2, R₂/M₁²=(1−1/L)(W−2)/(W−1) gives L. At W=2 a positive slope forces L=2. Hence H and p follow. The coefficient of n inside M₂ is 3B−d. For H≥2, d increases through 3B strictly between L=H−1 and L=H. For H≤1 the coefficient is negative in this branch. Solve for n and κ=np.

If M₁=0 then L=0. For H≥2 put u=H−2. Now

    M₂ = p² B(3n+2u)
    R₃ = p³ B[3n²+7un+2u(u−1)].

The ratio R₃²/M₂³ increases strictly with n. Differentiating gives the sign of 9n²+3un+10u²+18u. This fixes n and then the positive square root gives p. The code uses rational rates and exact square roots for the tests.

## Why these formulas hold

Each visible pair contributes κ when together. A visible event removes one light and leaves the other totals unchanged. At its site the number of visible pairs falls by l+h−1. A hidden heavy event adds two lights and removes one heavy, raising that number by l+2h−1. Conditional on an initial pair meeting, every other particle independently joins with probability 1/n. Averaging the two increments gives M₂. An initial hop contributes zero by stationarity of the placement. After an initial visible event the new locations are independent uniform again, which gives R₂ by counting the remaining visible pairs.

From only heavies, two losses in three events require a hidden contact followed by two visible ones. For the leading coefficient, condition on a specified initial contact in an infinitesimal interval at launch. Let X be the number of the u other heavies at the site, binomial with probability 1/n. There are 3+2X visible pairs there, and 1+X after one visible contact. Taking the expectation of their product and multiplying by pBκ² gives R₃.

## Recover the motion

Let l,h now be independent binomial draws with counts L,H and probability 1/n. Define

    f = B(h)(l+2h−1) − d(l,h)(l+h−1)
    g = d(l,h)[f(l−1,h)−f] + B(h)[f(l+2,h−1)−f].

Terms multiplied by zero are ignored. Then

    M₃ = κ³ n E[g] + 2ακp(d−3B).

The first term is the local contact operator applied twice to the visible pair count, summed over sites. In the other term the middle operation is a hop. An initially selected visible pair disappears, removing a co-located pair whose probability of separating per unit time is 2α. A hidden event creates three such pairs. Effects involving another initially independent particle average to zero by translation. This gives the displayed signs. An initial hop again averages out. Since d−3B is nonzero, the equation determines α.

The independent check starts with literal positions and derives the needed moments in 260 settings, including two sites, varying biases and rates. At n=1 hopping is invisible. Without an external time unit, rescaling time rescales both rates together. This is identification **within** a model, with no claim that another motion law cannot imitate these readings.
