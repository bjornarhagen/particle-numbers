# Must the observer actually see each loss?

Experimental · [One vessel](UNFORCED_WEIGHT.md) · [Two-event result](SECOND_DROP.md) · [Verifier](mean_weight.py) · [Control](mean_forward.py)

**No. The mean ordinary weight as a function of time already has the full information of the two-event test.** One could weigh separate repeated preparations once each at selected times. This claim assumes exact expectations. Actual data would contain sampling error.

Use the [same rates and notation](UNFORCED_WEIGHT.md). Write m(t)=E[W(t)] and let Gf be the sum over all contacts of their rates times the change in f. By conditioning on an initial infinitesimal interval, m⁽ʲ⁾(0) is G applied j times to W. This time include the visible jumps too.

Put d=L(W−1)/2, d₁=(L−1)(W−2)/2 and R equal to the heavy pair rate. Then

    m(0) = W
    m′(0) = −d
    m″(0) = d(d−d₁) − (W−1)R.

Every visible jump moves d to d₁. Every hidden jump increases it by W−1. This recovers L,H and z=(b−c)² for W>1 and λ≠μ. If H≥2 compare to the packet with a=0 at the same L,H,z, denoting differences from that calculation by Δ.

    Δm‴(0) = −(W−2)(λ−μ)a(H−z)/2
    Δm⁽⁴⁾(0) = −(W−2)(λ−μ)² aH(H−1)/4    when H=z.

For the third derivative apply G to the expression for the second. The only term sensitive to the light split is the effect of A-first heavy flips on the next R, exactly as in the [two-event calculation](SECOND_DROP.md). The remaining part of G³W is affine in z at fixed L,H. Indeed G²W is affine in z. Across a heavy event its coefficient stays fixed since W stays fixed. The rate-weighted change of z from heavy pairs is

    λ[9(H²−2H+z)/4 − 3(H−1)z] + μ(H²−z)/4,

also affine. Visible events have total rate independent of z and change W by the same amount.

At z=H the mean change of z from visible flips is zero. Their contribution to the difference of the affine terms therefore vanishes. In the remaining term proportional to a(H−z), non-flips give zero and every flip has the same new a, namely a−1. Their changes also cancel. Heavy contacts increase both packets' A counts by one and give the [hidden drift](SECOND_DROP.md) of H−z. This proves the fourth derivative. It separates every remaining light split for H≥2.

At λ=2, μ=1 the inputs I+3B+C and A+3B+C both start their mean curves with derivatives 9, −4, −56, 704 including order zero. At order four they give −6,737 and −6,758. The [balanced preparation](WELL_MIXED_VIEW.md) extends the result to any original packet. The code checks 1,650 recoveries and compares 405 derivatives with forward propagation of signed masses.

For any fixed finite catalogue of candidate packets, a single sufficiently early positive time already separates their distinct mean curves. Each pair has a nonzero leading difference of order at most four. Take the smallest of the resulting finitely many positive intervals. This existence argument may give exceedingly small separations.
