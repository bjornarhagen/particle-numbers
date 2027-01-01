# The smallest possible conjugate error gain

Experimental proof · [Canonical reset](REVERSIBLE_SCALE.md) · [Rational clock](RATIONAL_SCALE.md) · [Optimal inverse](minimal_recoil.py) · [Finite differences](gain_corners.py)

**For a clean reversible scale correction and values between −1 and 1, the smallest possible worst gain on companion-coordinate errors is 1+√d+d.** Here d is the protected input floor. We can improve on the simple rational flow if we are willing to prescribe the shape of a more complicated correction.

## What gets priced

On the prepared slice the momenta (n,z) become (n h(z)/z,h(z)) with z in [d²,1], 0<d<1, and h increasing smoothly with strictly positive derivative and range inside [d,1]. All other coordinates return to their prepared values. The law is specified on a neighborhood, so its derivatives are fixed. We bound |n/z|≤B and consider small errors in the two conjugate coordinates (q,r), measured by the larger absolute component in these fixed units. Other input errors are zero. We measure only this same pair of output coordinates to first order.

Put t=h(z), k(t)=z, a=k(t)/t, b=k′(t) and x=n/z. Pair the momentum tangents with the conjugate tangents using the preserved symplectic form. Since all other outputs on the prepared slice are constant, the conjugate-to-conjugate block is the inverse transpose of the momentum Jacobian, even if other variables respond to the errors. In coordinates it is

    q′ = a q,
    r′ = x(b−a) q + b r

to first order. The worst gain across |x|≤B is max(a, b+B|b−a|), by choosing the error signs. The canonical extension realizes exactly this block.

## A sharp lower bound for any B≥0

Let β=1/(1+B). The worst gain dominates

    (1+B)b−B a = d(k(t)/t^(1−β)) / d(t^β).

The inverse k runs from d² to 1 as t goes from t₀≥d to t₁≤1. The numerator of the secant slope in these coordinates is at least 1−d^(1+β), and the denominator is at most 1−d^β. Thus some point has gain at least

    C = (1−d^(1+β))/(1−d^β).

Choose t in [d,1] and set

    k(t) = C t + (1−C) t^(1−β).

This has k(d)=d² and k(1)=1. We have a≥d, b≥a, and (1+B)b−B a=C everywhere, so this attains the bound. Invert the increasing k to implement h and use the inverse-transpose lift. If a smooth extension through scale zero is desired, extend h slightly left of d², where h(z)>z. Join the identity to this extension using h̃(z)=z+χ(z)(h(z)−z) with smooth increasing cutoff χ rising from zero to one within that neighborhood. The derivative stays positive. The construction is local at the upper end.

At B=0 the answer is 1+d, attained by the forward affine segment h(z)=(z+d)/(1+d). At B=1 it is 1+√d+d. At d=0.1 these are 1.1 and about 1.416 respectively. The affine segment has gain 2.1 at B=1. The rational clock at its minimum exposure already has gain 21 at unit scale and B=1. Changing the allowed value range or units changes the optimum.

The check differentiates the inverse-defined forward map and tests the corner errors directly. This bound does not price realizing the nonlinear profile, keep a noisy ratio exact, or require strict attraction to unit scale. At the low endpoint the optimal rule only restores d. Repeated exposure can compound the gain.
