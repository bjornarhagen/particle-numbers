# The best common scale at fixed multiplication depth

Experimental · [Golden threshold](SCALE_GOLD.md) · [Exact rescaling](best_correction.py) · [Independent optimality check](correction_bounds.py)

**One layer can protect an input scale as low as 0.29560 if we allow the output of unit scale to change. Two layers reach about 0.06517.** These are sharp in the polynomial circuit below. The reciprocal golden ratio belongs to a more restrictive correction.

## Count a specific resource

Receive only the raw pair (n,z) from a [bilinear arithmetic gate](SCALE_PAIR.md). Each incoming scale was in [d,1], with 0<d<1, so z lies in [d²,1]. The correct answer is n/z. Allow additions, constants and fixed scalar coefficients without charging multiplicative depth. Binary products of two varying quantities cost one layer. Allow reuse of a signal, in parallel if needed. No thresholds, division, earlier inputs or external measurements are available in this circuit.

Output two polynomials U(n,z), V(n,z) with exactly the same ratio on an open input region and V positive and at most one throughout the operating domain, including zero answers for every scale. What is the largest uniform lower bound on V with g layers? Write m=2ᵍ. The answer is

    L = tanh²(m atanh d).

This is a depth bound. It does not price precision, copies, storage, fixed coefficients or travel time.

## Attainment with one repeated template

If the current scale is in [a,1], take c=2/(1+a) and multiply both coordinates by c(2−cz). The new denominator is 1−(1−cz)². Its values are in [4a/(1+a)²,1], with the minimum at both endpoints. The signal and scale updates can be performed in parallel. Start with a=d² and use the new lower bound for the next layer. The identity 4 tanh² x/(1+tanh² x)²=tanh²(2x) proves the formula. Coefficients are determined before any data arrive.

## Why looking at the numerator cannot help this worst case

Exact ratio preservation gives zU=nV as a polynomial identity. Setting z=0 gives V(n,0)=0. The slice p(z)=V(0,z) therefore satisfies p(0)=0 and has degree at most m, since each layer at most doubles total degree. It must have the same guaranteed bounds on [d²,1].

Use the [Chebyshev alternation argument](https://www.damtp.cam.ac.uk/user/na/PartIIIat/b07.pdf#page=2). If l is a lower bound for p, then q=1−2p/(1+l) equals one at zero and has magnitude at most (1−l)/(1+l) on the interval. Map the interval to [−1,1] by x=(1+d²−2z)/(1−d²). Zero maps to x₀=(1+d²)/(1−d²)>1. The least possible maximum magnitude of q is 1/Tₘ(x₀), attained by Tₘ(x)/Tₘ(x₀) where Tₘ(cos θ)=cos(mθ). A strictly better polynomial would differ from it with alternating signs at all m+1 extrema, hence have at least m distinct intervening zeros of the difference plus one at x₀. This exceeds its degree.

Since Tₘ(x₀)=cosh(2m atanh d), rearrangement gives l≤L. The independent test also computes interpolation weights at zero and checks which bounds are attained at each alternating point. No transcendental evaluation is needed to run the rational correction itself.

## How many layers?

To keep every later input in the same interval require L≥d. The least number is the ceiling of log₂(atanh(√d)/atanh d). The crossing is unique for each g≥1. Indeed with x=√d the ratio atanh x / atanh(x²) equals the ratio of integrals from zero to x of 1/(1−t²) and 2t/(1−t⁴). The ratio of the integrands (1+t²)/(2t) decreases strictly there, so its weighted average decreases too. The ratio tends from infinity to one.

For d=0.1 two layers guarantee about 0.14523, compared with 0.01 without correction. The check covers 255 rational scales and 15 independent interpolation certificates. The [noise study](NOISY_SCALE.md) explains the need for slack. This result assumes a polynomial correction after a raw pair has been formed. Access to the two original scales separately changes the lower-bound problem.
