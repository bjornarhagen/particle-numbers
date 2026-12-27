# 256 · What survives when we average the phase current?

**For a pure angular wave of one degree ℓ, finitely many great-circle averages determine winding on every zero-free loop.** When the real and imaginary parts are linearly independent, those averages also determine which loops meet a zero. They can leave the intensity unknown.

This is a result about exact observables in the [254 angular model](../254-octupole/PLAN.md#what-is-measured). It requires the same normalization on every circle. A common unknown positive factor is harmless. A sign convention matters because reversing all signs allows conjugation, which reverses winding.

## The information the averages keep

Write the angular wave as f=P+iQ. Each measured mean averages P times the rate of change of Q minus Q times the rate of change of P along an oriented great circle. We divide by the mean intensity over the entire sphere.

In a real basis of angular harmonics, the measurement is linear in the signed areas P_i Q_j−P_j Q_i divided by that same intensity. There are D=ℓ(2ℓ+1) such coordinates. The [spanning argument](PLAN.md#an-invertible-linear-transformation) shows that none are invisible to all directions. It suffices to use the D unit normals proportional to

    (1,i,j)    for i,j≥0 integers with i+j≤2ℓ−1.

For example at degree two this uses ten directions for every loop. [255](../255-seven/) addresses the different question of a single chosen great circle. Our count comes from inverting a linear map on all skew arrays. We do not claim a minimum number of directions for pure states.

If at least one area is nonzero, the reconstructed array gives the oriented plane of P,Q. All explanations differ by an orientation-preserving invertible change of the two coordinates. Such a change cannot create a zero or change a turn. It can stretch one coordinate at the expense of the other. With P+iQ=(x+iy)^ℓ, the waves 2P+iQ and P+2iQ give identical means. Their intensities differ by a factor of four on the positive x axis.

If all areas vanish, the wave is real up to a constant phase and every defined winding is zero. The means alone need not give its zeros. At ℓ=0 the wave is a nonzero constant and no observations are needed.

## Why high angular moments matter

For ℓ≥1 the moment ⟨L_n^{2ℓ−1}⟩ alone at those directions also suffices. So does any single higher odd power. The [proof](PLAN.md#a-single-high-power-also-suffices) expands a rotational overlap into powers of the cosine of the angle between two axes. Every required odd power occurs with positive weight.

Conversely, even **all powers through 2ℓ−2 in every direction** can miss two turns. Consider

    f± = (x+iy)^ℓ ± z(x−iy)^{ℓ−1}.

The two terms have azimuthal frequencies ℓ and 1−ℓ. One angular momentum operation changes frequency by at most one. It takes at least 2ℓ−1 operations to bridge that gap, so lower moments cannot see the sign between the terms.

Let p=2ℓ−1 and take the normal proportional to (1+1/p²,0,1). Both fields stay clear of zero on this circle. The [signed crossing count](PLAN.md#which-angular-moments-are-needed) gives ℓ−2 turns for the plus state and ℓ for the minus state. Moving a coefficient through a value that creates a zero also shows why no positive noise tolerance works uniformly, even if all mean directions are available.

## Checks and scope

Both exact implementations agreed on [203 rows](tests.csv). One integrates projected monomials on circles. The other applies an [odd polynomial](orders.csv) in angular momentum. We also compared counts of sign multiplicities with the binomial distribution in the single-power test.

| ℓ | Rank for means and for powers p or p+2 | Rank for p−2 | Winding pair |
|---:|---:|---:|---:|
| 1 | 3 | — | −1, 1 |
| 2 | 10 | 3 | 0, 2 |
| 3 | 21 | 10 | 1, 3 |
| 4 | 36 | 21 | 2, 4 |
| 5 | 55 | 36 | 3, 5 |
| 6 | 78 | 55 | 4, 6 |

Every sample wedge was recovered and every root count resolved. There were no forecast misses. The finite checks complement the all-degree proofs. The results assume pure angular states at one fixed degree and exact mathematical readings. They do not cover arbitrary shell mixtures or establish access to these moments on a physical instrument.

Use `python run.py 256` and `python -B experiments/256-circles/check.py --details`. The [plan](PLAN.md#registered-checks) gives the basis, integer scalings and test conventions. In the table of rows, `equator` is the scaled sectoral signal vanishing for normals in the xy plane. The three power columns use p−2, p and p+2 respectively.
