# 135 · How precisely must the cubic memory be read?

[134](../134-six/) recovered a six-mark ring from exact readings. The direct base-seven decoder multiplies its last raw reading by 7⁵¹. Can we get a useful guarantee with much coarser measurements if we compare candidate rings instead?

## One fixed experiment

Use all 10,966 six-mark rotation classes on 27 slots, retaining direction. Compare all 60,121,095 unordered pairs. For a binary pattern X and a common known retention 0 ≤ r ≤ 1 let

    Wₜ = Σ_{0≤j<t} rʲ,
    Hₜ(X) = Σᵢ (Σ_{0≤j<t} rʲ X(i−j))³ / (27 Wₜ³).

Each reading is in [0,1]. The denominator fixes the gain of the linear memory on an all-one input. Observe t = 1,…,18 in order. Compare two rings by the largest absolute difference at any of those times, D(X,Y). Let δ(r) be the smallest D among the pairs. Use exact integer arithmetic at retentions 1/7, 1/3, 1/2, 3/4, 9/10, 1 and the lower endpoint of a bracket fixed below.

**Test.** We expect the hardest pair by word length in [126](../126-gaps/) to attain the smallest D at the retention that maximizes its own D. If so this gives a global optimum for this measurement. Any closer competitor in the bracket challenges that argument. Keep the rational results even if the optimality certificate fails. We do not assume the same pair minimizes D at the other retentions.

## Upper bound from one pair

Take X = (0,4,8,13,18,22), Y = (0,4,8,13,17,22). All readings through t=17 agree for all retentions. At t=18 the only changed triple with both endpoints marked moves the interior position from 8 in Y to 9 in X. The delays are 17,8,0 in X and 17,9,0 in Y. Hence

    δ(r) ≤ G(r) = 6 r²⁵ (1−r) / (27 W₁₈³).

In particular seventeen readings have zero minimum separation, and equal weights at r=1 fail even with eighteen. As a second control follow the [original pair](../102-windows/) X = (0,1,6,10,12,19), Y = (0,6,7,12,16,25). At t=7 its gap should be 6 r⁸ / (27 W₇³). Also measure the worst separation using only t=18, to test what earlier readings contribute.

Inside (0,1), multiplying the logarithmic derivative of G by r(1−r)(1−r¹⁸) gives

    f(r) = 25 − 29r + 29r¹⁸ − 25r¹⁹.

This is strictly convex since f″ = 18 r¹⁶(493−475r) > 0. It starts positive and f(1)=0 with f′(1)=18. Its single interior root r₀ uniquely maximizes G. Before testing the rings, integer evaluation gave f(ℓ)>0>f(u) at

    ℓ = 16440139708703643547 / 2⁶⁴,    u = ℓ + 2⁻⁶⁴.

Certify that all other pairs have D strictly above G throughout this closed bracket. Success would prove δ(r₀) = G(r₀) exactly. The rational computation at ℓ by itself would only give a nearby achievable guarantee.

## Two exhaustive tests

For r=p/q the driver forms the unnormalized linear sums multiplied by q^(t−1), then cubes and adds them. At a given t all denominators are the same. Start with all rings in one group. Within each surviving group, sort the readings and split wherever a successive gap exceeds G. Any pair split this way has D > G. Keep every pair within each final group and calculate D directly. Report how many minimize D and the lexicographically first minimizing pair of integer masks in least rotations, with bit i marking position i.

For the bracket, enclose each reading by using the numerator at ℓ and the denominator at u for a lower bound, and conversely for an upper bound. Both unnormalized parts are increasing or constant. Bound G by taking its three positive factors r²⁵, 1−r and W₁₈⁻³ at their respective maximum or minimum endpoints. Sort each group by lower endpoint and split when the next lower endpoint exceeds the **running maximum** upper endpoint by more than the upper bound for G. Test all surviving pairs except the known pair directly using these interval bounds.

The checker enumerates rotation classes independently and uses endpoint pair and triple counts to reconstruct the cubic readings. It puts readings into bins of size G, retaining same-bin and adjacent-bin pairs. At zero threshold use exact matches. For the bracket it works at ℓ with a larger threshold. Each normalized linear sum has derivative bounded in absolute value by (t−1)/ℓ, by the quotient rule and 0 ≤ X ≤ 1. Cubing multiplies that bound by at most three. Thus every D, including G, changes by at most 102(u−ℓ)/ℓ. Showing every other D(ℓ) exceeds G(ℓ)+204(u−ℓ)/ℓ suffices independently. Report any disagreement. Use exact comparisons throughout.

## Two different meanings of precision

* With arbitrary errors of magnitude at most e in each scalar measurement, every input is identifiable if 2e < δ. Conversely at e = δ/2 the midpoint between two closest vectors is consistent with both inputs. This is an exact threshold for arbitrary additive errors, assuming perfect gains and a known list of candidate rings.
* Rounding each scalar to the nearest multiple of B^(−d) gives a sufficient guarantee when B^(−d) < δ. Report the least nonnegative d meeting this strict criterion for B = 10 and B = 2. Separately test **all** smaller d to find the first d where the actual rounded histories distinguish every pair with exact inputs and halves rounded up. A specific rounding grid can work below the sufficient bound. No monotonicity of the grid test is assumed.

Save the rational cases in `cases.csv` and the time-by-time signed differences for a closest pair and the two controls in `witnesses.csv`. These tests concern a fixed input size and a calibrated sensor. They do not model retention drift, noisy launch positions, or errors in a wave calculation.
