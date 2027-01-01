# Can weak local consistency select multiplication?

Experimental · [Original question](MOTION_LAWS.md) · [Three-position probes](ONE_STOCK.md) · [Taylor checks](bounded_motion.py) · [Controls](motion_interval.py)

**In the plane, small-strength tests can force ordinary multiplication throughout a specified working interval.** The velocities need not be supplied. The assumptions still include additive motion parameters, an ordinary mean, access to a continuum of preparations and exact derivatives. This is an implication inside a model.

## The tests

Use the two smooth complete one-parameter groups Φ and Ψ of the [motion question](MOTION_LAWS.md). Write K(a,b) for the vertical mean after applying Φₐ and then Ψᵦ to one compact centered working blank. Choose a closed interval I containing [0,1] and a neighborhood of zero.

1. For each [three-position probe](ONE_STOCK.md) Xz let h(b) be its vertical mean after just Ψᵦ. Require h(h(b))−h(b) to vanish through second order at b=0. At one probe require h′(0)=0 to select the absorbing branch.
2. On the working blank require K(a,0)=K(0,a) and K(a,1)=K(1,a) for a in I. Require K(1,1)≠0.
3. Require K(1,K(1,b))−K(K(1,1),b) to vanish through third order at zero.

First allow arbitrary z in the plane. A bounded version follows below. If all experiments must use strengths in I, take K(1,1) in I.

## Two derivatives determine a linear field

Let D be differentiation along the generator of Ψ and write (u,v) for coordinates. Since h(0)=0 the first test gives h′(0)²=h′(0). This derivative varies continuously with z, so it vanishes everywhere. Then the second derivative of h(h(b)) at zero vanishes, forcing h″(0)=0 as well.

Thus both Dv and D²v average to zero on every scaled probe, including the point z=0. The [contraction argument](ONE_STOCK.md) makes both linear functions of position. Write Dv=r u+s v. If r=0 the second motion multiplies the vertical coordinate by exp(sb). Centering and exchange at zero would then give K(1,1)=0. Hence r≠0, and Du=(D²v−s Dv)/r is linear too. Denote the two-by-two generator by L.

## One more derivative removes curvature

The second motion is now exp(bL). Its vertical component is R(b)u+S(b)v. Exchange at zero forces the vertical mean after the first motion to vanish for a in I. Write U(a) for the resulting horizontal mean, so K(a,b)=U(a)R(b) there. In particular f(b)=K(1,b)=U(1)R(b) has f′(0)≠0. Even if c=K(1,1) lies outside I, the grouping test at b=0 forces K(c,0)=0. Thus K(c,b) is a constant multiple of f(b).

Write f(b)=p b+q b²+t b³+O(b⁴). Matching first derivatives says the multiple is p. The second and third comparisons give q p²=0 and then t p³=0. This forces the lower-left entries of L² and L³ to vanish. By the two-by-two matrix identity L²=(trace L)L−(det L)Id and r≠0, the trace and determinant vanish. Hence L²=0 and R(b)=rb. Finally exchange at one gives U(a)=a U(1), proving

    K(a,b)=K(1,1) ab     for a in I and every real b.

Setting one unit K(1,1)=1 fixes the scale. There is a shorter test when c=K(1,1) belongs to I, including the normalized case. First-order grouping gives U(c)=r U(1)². Exchange at c and 1 then implies R(c)=rc. Second-order grouping forces trace L=0. If det L is positive or negative, R(c)/r is respectively sin(ωc)/ω or sinh(ωc)/ω with ω=√|det L|. Neither equals c for nonzero c. Thus the third derivative is unnecessary in that case. If the second motion preserves area, the trace is already zero and first-order grouping suffices on the working blank.

The general grouping proof uses only three coefficients. The verifier checks 2,058 active integer matrices. Eighteen pass. That count reflects the chosen grid. A rotation illustrates why lower-order comparisons alone lose information at the scalar composition step.

## Where the guarantee stops

It suffices to probe z on a ball covering the working states and all intervening Ψ trajectories for the tested inputs, including those used for grouping. The proof then identifies the generator on that ball, and the conclusion holds only for trajectories staying there. Bounded strengths do not alone guarantee bounded reach.

Even with unrestricted z probes, the first input need not extrapolate. Use a working point at the origin and a smooth increasing coordinate change g(t)=t for t≤1 and t+exp(−1/(t−1)) for t>1. Use horizontal motion u↦g(g⁻¹(u)+a) and ordinary shear. On I=[−1,1] all tests pass exactly. At (2,1) the reading is 2+exp(−1). This is a complete smooth group. Area preservation of the first motion was not assumed. The tests also permit the hidden-channel failure in [the three-position experiment](ONE_STOCK.md).
