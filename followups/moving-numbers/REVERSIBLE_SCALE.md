# Where does a stabilized scale keep its history?

Experimental · [Optimal polynomial](BEST_CORRECTION.md) · [Golden threshold](SCALE_GOLD.md) · [Reversible lift](reversible_scale.py) · [Checks](scale_symmetry.py)

**A smooth reversible correction can maintain a positive scale indefinitely on exact inputs. Near the golden threshold it becomes extremely sensitive in another coordinate.** The cheaper folded rule loses which side of the fold the input came from. A device using that rule must leave some information elsewhere.

## What must return

Treat the pair (n,z) as two momenta, with conjugate coordinates (q,r) prepared at zero. Demand an in-place correction, with the same ratio n/z and all other variables restored at a common read time. An external schedule may depend on time, independently of the input. This is a test of the correction alone. A complete multiplication also needs to account for its operands.

The optimal quadratic with c=2/(1+d²) sends both z=d² and z=1 to the same scale c z(2−c z). At n=0 the complete output would be identical for two different inputs. Even the increasing rule z(2−z) has zero derivative at one. The input tangent along the zero numerator would disappear there, which a smooth invertible map with smooth inverse cannot do.

## The sharp restriction for quadratics

Take 0<d<1. Restrict to a common linear gain g, with h(z)=z g(z) increasing on [d²,1] and values in [d,1]. Write A=h(1)≤1 and s=h′(1). Then

    h(z) = A z + (A−s) z(1−z) ≤ z + (1−s) z(1−z).
    h(d²) ≥ d  implies  s ≤ 1 − 1/[d(1+d)] = α.

The smooth inverse requires s>0. Thus d must strictly exceed (√5−1)/2. Conversely choose s=α and A=1. Then h(d²)=d, h(1)=1 and h′≥α>0. A decreasing quadratic cannot lower the threshold either. With a=d² it has h(1)=h(a)(2a−1)/a²+(1−a)h′(a)/a, which is negative for a≤1/2 since the inverse requires h′(a)<0. This already excludes every d at or below the golden threshold. Injectivity on an interval requires monotonicity. Other degrees and extra output states are separate cases.

## A canonical extension

Set g=1+(1−α)(1−z) and use

    n′=gn,      z′=gz,      q′=q/g,
    r′=(r+(1−α)nq/g)/h′(z).

Substitution gives q′ dn′+r′ dz′=q dn+r dz, so the map preserves the canonical two-form. The monotone scale makes the inverse unique on the image. Zero conjugate coordinates remain zero. One scheduled realization interpolates Fₜ=(1−t)Id+tF on the momenta, 0≤t≤1. Its diagonal derivatives stay positive. With Wₜ=(∂ₜFₜ) composed with the inverse of Fₜ, the Hamiltonian −(q,r)·Wₜ(n,z) yields the displayed map by Hamilton's equations. This is a local construction around the operating region. It assumes timing and supplies no positive energy or autonomous clock guarantee.

At n=0,z=1,q=0 each pass amplifies an r offset by 1/α, more than two. At d=2/3 the factor is ten. For derivative 1/4 six passes give 4,096. At n=0 the z tangent on the prepared slice maps to h′ times the z tangent, since every other coordinate is restored or fixed there. Preserving its symplectic pairing with the r tangent forces ∂r′/∂r=1/h′ even for other smooth canonical extensions with the same reset condition. This is a local sensitivity. It gives no universal energy cost. A separate check differentiates the full four-coordinate map numerically away from the prepared slice.
