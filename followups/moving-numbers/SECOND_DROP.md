# The second weight drop can reveal the light particles

Experimental theorem · [One-vessel model and notation](UNFORCED_WEIGHT.md) · [Verifier](second_drop.py) · [Control](square_drift.py)

**At distinct positive rates λ and μ, the joint waiting law of the first two visible losses, together with the initial weight, determines (i,a,{b,c}) whenever H≥2.** This uses no additional contact types. One exceptional family needs an extra derivative of the same law. The conclusion is about exact distributions of repeated trials.

Let T be the first drop time and U the subsequent waiting time to the second, with missing events at infinity. Define F(t,u)dt as the probability of a first drop in dt at t followed by U>u, to first order in dt. Write K=Fᵤᵤ(0,0) and J=Fₜᵤᵤ(0,0), with right derivatives. These are features of the observable trajectory.

The first-drop law gives L,H,z=(b−c)². For any measurement Q let Q₀ denote its value with the same L,b,c but all L light particles set to I. It can be calculated from the known table, with either orientation of b,c.

## Usual case

    K − K₀ = −(W−2)(λ−μ)a(H−z)/2.

After an immediate visible drop the new light count is L−1 and the new total weight is W−1. Apply the [curvature formula](UNFORCED_WEIGHT.md) at that state, summing over all possible first visible contacts weighted by their rates. Only a left A before a heavy partner flips its label. The changes in z are 4−4h on B and 4+4h on C, at total rates ab/2 and ac/2. The rate-weighted change is 2a(H−z). The hidden rate R has coefficient (λ−μ)/4 on z. This proves the formula. If H≠z it gives a, and i=L−a.

## The cancellation at a square

If H=z the first contrast vanishes. A hidden encounter before the first drop now helps.

    J − J₀ = −(W−2)(λ−μ)² H(H−1) a / 4.

To see this, apply the no-loss generator to K. The starting difference K−K₀ is zero. Each hidden event creates an A on both sides of the comparison so the difference in A counts remains a. The new H is H−1. The rate-weighted sum of the new values of H−z is (λ−μ)H(H−1)/2. In detail, BB and CC change h by −3 and +3. Mixed encounters change it by ±1 equally. At z=H the matching and mixed pair counts both equal H(H−1)/4. Matching contributes λH(H−1)/2 to the sum, mixed contributes −μH(H−1)/2. Substitution into the first formula gives the second one.

Example at λ=2, μ=1 with heavy counts 3 and 1. One I or one A gives the same W=9, first slope −4, first curvature −56 and K=−252. But J is 5,271 for I and 5,250 for A. Their difference is exactly 21 in magnitude.

## Limits and tests

With zero or one heavy particle there is no heavy contact. H stays constant and the entire visible process depends only on L,H. With at least two, swapping B,C globally still preserves the law. The theorem reaches that symmetry limit. The exceptional coefficient scales as the **square** of the rate gap, so exact identifiability gives no promise of convenient inference with nearby rates.

The verifier reconstructs 1,650 packets across three rate pairs including 150 cases on the exceptional branch. The control verifies the hidden drift at 117 choices through H=1,600 and checks twenty small families with H≤1.
