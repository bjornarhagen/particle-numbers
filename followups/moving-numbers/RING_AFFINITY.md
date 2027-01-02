# Costing a detector before trusting its apparent advantage

Experimental application of established hypothesis testing · [Launch comparison](RING_GAIN.md) · [Verifier](ring_affinity.py) · [Control](ring_affinity_check.py)

At a stop rate of 1/2 the uniform-start IIB versus IAB test needs **at least 20,509,134 copies** for both errors at most 1%. This strengthens the earlier 6,100,212 lower bound with exactly the same data and observation contract. The two results are consistent. Neither is a measured sample count.

## Recover the sharper lower bound

For the two terminal weight distributions p,r set A=Σ√(pⱼrⱼ). Their affinity after N independent observations is Aᴺ. A decision with both errors ≤0.01 requires total variation distance ≥0.98. Cauchy–Schwarz applied to the sum and difference of square roots bounds this distance by √(1−A²ᴺ). Previously we relaxed this further. Keeping the power gives

    A²ᴺ ≤ 0.0396,    N ≥ −log(0.0396)/(−2 log A).

Use −log(0.0396)>3.2289 and −log A≤(1−A)/A. Round each radical down before substituting. The code bounds the exponential series by a rational prefix plus a geometric upper tail. This avoids sensitivity to floating-point logarithms near one.

## A test that also works for sets of possible laws

For positive numbers Mⱼ, report A-type light when the product of the multipliers of the observations exceeds one. Under I the error is bounded by (ΣpⱼMⱼ)ᴺ, by Markov's inequality. Under A use (Σrⱼ/Mⱼ)ᴺ. The same bounds hold with the worst conditional mean at each step, even for changing laws provided every conditional distribution is covered. Sum log multipliers in an implementation to control numerical range.

For two specified laws the choice Mⱼ=√(rⱼ/pⱼ) makes both factors equal to A. No positive multiplier improves the worse factor by Cauchy–Schwarz. For compact convex sets of strictly positive histograms the corresponding starting point is a pair maximizing affinity. The two one-sided derivative inequalities at that pair give the same factor bounds throughout both sets. A proposed multiplier can also be checked directly without proving it optimal.

This is the discrete observation method in [Goldenshluger, Juditsky and Nemirovski, section 2.3.2](https://arxiv.org/pdf/1311.6765#page=7). The application here uses three weight readings and rational certificates. The theory is established.

## Related work and scope

[Population protocols](https://www.cs.yale.edu/homes/aspnes/papers/power-of-population-protocols.pdf) give a familiar setting for parity computed by local updates. They motivate checking both the aggregation and how an answer is consumed. Our mobile particles can change population and use timed readouts. Stable consensus under fair interactions is a different requirement. The [Vicsek model](https://arxiv.org/abs/cond-mat/0611743) provides a physical comparison involving self-propelled particles and local alignment. Fair headings or correlated collisions in a finite ring by themselves establish no collective phase transition.
