# How many consecutive frequencies does a tilted interval need?

Experimental · [General width test](WIDTH_TEST.md) · [Calibrated readings](tilted_probes.py) · [Sharpness](probe_count.py) · [One direct average](TILTED_WINDOW.md)

**For a drift radius R below one, exactly floor(1/(1−R)) consecutive positive frequencies suffice in the calibrated list below.** A skew continuous cloud can have no real Fourier zero at all. Weighting the readings by a known exponential restores a family of zeros. This counts paired readings at consecutive frequencies starting from the first. It is not a lower bound on arbitrary observers.

Let T have density exp(θx)/Z on [−1,1] with θ>0, Z=2 sinh θ/θ. Its mean is m=coth θ−1/θ. Use X=T−m in u=X+S, v=Y+bu with X independent of (S,Y), |S|≤R and E|Y| finite. Write P(z)=E exp(zX). Its zeros are simple and occur at ζⱼ=−θ+iπj for nonzero integers j. This follows from integrating the exponential, treating θ+z=0 by continuity.

At each positive index form two complex averages

    Dⱼ=E u exp(ζⱼu)=P′(ζⱼ) E exp(ζⱼ S),
    Nⱼ=E v exp(ζⱼu)=bDⱼ.

Both identities follow by conditioning. Normalize the shift law by weighting it proportionally to exp(−θ S). Up to known nonzero derivative factors and a positive common mass, the denominators are its circular moments μⱼ=mean exp(iπjS).

## Prove the count

Take k≥1. If μ₁ through μₖ vanish, consider A(x)=Σ aⱼ exp(ijx) for j=0,…,k−1 with Σ|aⱼ|²=1. Under x=πS in the normalized law, mean |A|²=1 and mean cos(x)|A|² equals the quadratic form with off-diagonals 1/2 immediately above and below a zero diagonal. This uses only the first k moments.

The smallest eigenvalue is −cos(π/(k+1)), as seen from alternating signs times sin((j+1)π/(k+1)) and the other sine modes. Yet cos x≥cos(πR) throughout the arc. Thus if R<k/(k+1), all k moments cannot vanish. Quantitatively use that same eigenvector and expand (cos x−cos(πR))|A|². Its constant term is −[cos(π/(k+1))+cos(πR)]. The sum of absolute coefficients is at most (1+|cos(πR)|)k by Cauchy–Schwarz. Its expectation is nonnegative. This bounds the largest moment magnitude below by the positive gap divided by that coefficient bound.

Conversely k+1 equally spaced points from −k/(k+1) to k/(k+1) cancel those k moments, since their phases are a rotated set of roots of unity. Undo the tilt by giving original masses proportional to exp(θS). The smallest k guaranteeing detection is therefore the stated floor. At R=1/2 the first reading can vanish exactly and the second recovers the slope. At R=0.9 the worst case needs ten positive indices. The [direct alternative](TILTED_WINDOW.md) changes the allowed weighting function instead of extending the list.
