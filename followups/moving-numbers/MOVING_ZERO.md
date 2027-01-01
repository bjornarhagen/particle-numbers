# How much of the past must a local reader know?

Experimental · [Pairwise criterion](CARRIER_PAIRS.md) · [Equations](moving_zero.py) · [Past histories](history_check.py)

**Two carriers can look identical throughout the observation window, yet require incompatible ways to read the same ordinary product.** If the carrier never changes sign or vanishes in that window, every stable linear reader is forced to use one particular point. The location depends on the area accumulated before the window opened.

The result uses the entire normalized mixed response V of the two-string-link experiment restricted to a fixed compact observation set W, with the uniform norm. The input directions are all smooth signed pulses. The carrier f is known only to belong to a family. Write F for its primitive with zero integration constant before the launch.

## A complete test for one bounded linear reader

On continuous records a fixed bounded linear reader is integration against a finite signed measure μ on W. This is the Riesz representation theorem. For every candidate f and every continuous function q on the range interval [0,max F²] require

    ∫ f q(F²) dμ = q(0),
    ∫ F³ q(F²) dμ = 0.

These conditions are necessary and sufficient. The [kernel comparison](CARRIER_PAIRS.md) gives them for monomials by matching the even and odd powers of separation. Polynomials approximate continuous functions uniformly on the compact interval. Conversely the two equations integrate the absolutely convergent mixed series to its constant term. A finite set of sensors gives the earlier level equations.

Testing the first equation with continuous functions decreasing to the indicator of zero gives

    Σ_{s in W, F(s)=0, f(s)≠0} f(s) μ({s}) = 1.

These particular zeros are isolated because F′=f is nonzero there. Hence they form a countable set. Intervals on which F stays zero contribute nothing. If k carriers have disjoint such sets and |f|≤H, the total variation of μ must be at least k/H. An infinite family of disjoint sets with bounded heights defeats every fixed bounded linear observation even on the whole profile. This argument by itself leaves nonlinear rules open.

## A stronger local obstruction

Suppose W is an interval and f has no zero on it. Then F is strictly monotone. Transfer μ to the F coordinate and consider each nonzero radius r=|F|. Write μ₊, μ₋ for the measures of the positive and negative branches in this radius, using zero on a missing branch. Away from radius zero the second equation gives μ₊=μ₋, since one can divide by r³ on every closed subinterval separated from zero. The first gives f₊ μ₊ + f₋ μ₋=0, where f₊ and f₋ are the carrier heights on those branches. On the overlap they have the same nonzero sign. Thus both measures vanish off zero.

The only possible linear reader is evaluation at the unique crossing c in W divided by f(c). If the crossing is outside W there is none. Two candidates with different crossing locations or different heights there have no common linear reader. By the [pairwise criterion](CARRIER_PAIRS.md), no single Lipschitz decoder, even a nonlinear one, can recover all the products in this window.

For a concrete example let f=1 on [0,1] in local units and set F(0)=−c. On the preceding interval [−1,0] put t=s+1 and take

    f(s) = 3t²−2t³ − 30(c+1/2)t²(1−t)².

It joins continuously with matching slope at both ends. All 0<c<1 give the same local f. The integral before opening the window places the crossing at c. The profile can be tapered afterwards, its area reset with a later bump, then the whole preparation rescaled into the allowed carrier slot.

## A control outside that window

For four fixed sensors, take rows (F values, f values)

    A   (0, 1, 0,−1)    (1,1, 1,−1)
    B   (1, 0,−1, 0)    (1,1,−1, 1).

These data can be realized at distinct interior points by smooth local interpolation of the primitive with prescribed derivatives and a compact cutoff. Overall scaling can be absorbed into the gain. The two rows share no crossing point, yet weights 1/2 at each sensor give an exact common reading. Nonzero levels cancel. The observation set and the sign hypothesis both matter.
