# Can an encounter rule create the contrast without comparing labels?

Experimental classification · [One-vessel model](UNFORCED_WEIGHT.md) · [Verifier](rooms_and_speeds.py) · [Control](rate_identities.py)

**Yes. Independent location choices and independent velocities produce opposite rate differences.** With light pair rates normalized to one, the two models share only one rate point. There is no contrast at that point.

Write λ for the rate on BB and CC, μ on BC. Assume every light-light and light-heavy pair has rate one. These assumptions are part of the comparison. In both constructions an individual particle draws a physical attribute from its own distribution. The subsequent contact test uses only the two attributes. Draws are independent and fresh at each attempt. This is a rapid mixing idealization, not a description of persistent trajectories.

| Mechanism | Exactly feasible nonnegative rates |
| --- | --- |
| Same location | λ≥μ and λ+μ≥2 |
| Relative speed in one dimension | λ≤μ and λ+μ≤2 |

## Same location

An encounter inside location j has intensity κⱼ. Independent occupancy laws pₓ give K(x,y)=Σⱼ κⱼpₓⱼpᵧⱼ. This is a matrix of inner products of vectors with components √κⱼ pₓⱼ. Local contact models have a long history, including the [same-cell rule discussed by Hellander and Petzold](https://arxiv.org/pdf/1503.07279#page=5).

Apply the squared distance identity first to B,C and then to their equal mixture and a light particle. The distances squared are 2(λ−μ) and (λ+μ)/2−1 respectively. Both are nonnegative.

Conversely put t=(λ+μ)/2, r=√((λ−μ)/(2t)). Give every light particle location probabilities

    w = (1/(2t), 1/(2t), 1−1/t).

Use contact intensities 1/wⱼ, omitting a zero-probability room. Give B probabilities ((1+r)/2,(1−r)/2,0) and exchange the first two for C. The resulting rates are t(1+r²) and t(1−r²), with every light contact at one. The [earlier choice](FRESH_SPLITS.md) λ=2, μ=1 uses three equally weighted rooms and r=1/√3. At strict inequalities the matrix has rank three, so fewer than three rooms cannot work in this class.

## Relative speed

Take K(x,y)=E|Uₓ−Uᵧ| for independent one-dimensional velocities with finite first moments. Rate proportional to relative speed is a familiar [collision sampling assumption](https://arxiv.org/pdf/0704.2969#page=1). We specify a one-dimensional model with a constant factor. For velocity distribution functions Fₓ,Fᵧ the [energy distance identity](https://pages.stat.wisc.edu/~wahba/stat860public/pdf4/Energy/JSPI5102.pdf#page=4) gives

    2K(x,y)−K(x,x)−K(y,y) = 2 ∫ (Fₓ−Fᵧ)².

One proof writes absolute difference as the integral of the indicator that two draws are on opposite sides of each threshold. The same two comparisons now give μ≥λ and (λ+μ)/2≤1.

For sufficiency use t=(λ+μ)/2 and r=√((μ−λ)/(2t)). Light velocities are ±1 with equal chances. B chooses ±t with chances (1±r)/2. Reverse the bias for C. Then λ=t(1−r²), μ=t(1+r²). If t=0 set both heavy velocities to zero. Light rates remain one.

## What the rate reveals

A rate pair strictly inside either region rules out the other mechanism under these assumptions. Rates outside both do not select either explanation. The numerical experiment checks 1,860 constructed matrices and tests both identities on 2,025 pairs of arbitrary probability vectors. Boundary cases with zero rate lie outside the earlier strictly positive reconstruction theorem.

The underlying table does not assign a velocity or location bias. These constructions move the supplied distinction to one-particle behaviour. For the finite distributions above one may use a common Poisson attempt rate bounding all conditional rates and accept with proportional probability. The average rates then follow exactly by independent thinning. Reusing the same position across successive attempts requires a separate test.
