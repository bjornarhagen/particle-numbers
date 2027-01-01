# Skipping frequencies cannot beat the consecutive count

Experimental · [Tilted interval](TILTED_PROBES.md) · [Construct an invisible shift](any_probes.py) · [Sign test](probe_signs.py) · [Alternative reader](TILTED_WINDOW.md)

**No k distinct calibrated frequencies guarantee a nonzero response at R≥k/(k+1).** The first k work for every smaller R. This makes floor(1/(1−R)) the best worst-case count for 0≤R<1, even if we skip frequencies. This counts ideal complex pairs on the [tilted interval](TILTED_PROBES.md), with each pair costing up to four real averages. A [specially shaped direct weight](TILTED_WINDOW.md) changes the observation class.

Let D be any k positive integer indices. We need a probability law on [−k/(k+1),k/(k+1)] whose moments E exp(iπjS) vanish for j in D. After constructing it, undo the tilt by weighting the actual shift probabilities proportionally to exp(θS). The two readings at each chosen index then both vanish independently of b. Negative indices only give conjugates.

## A finite construction

Start with zeros at negative integers. At each successive position j≥0 put a one if all positions j−d, d in D, are zero. Otherwise put zero. Only the last max D bits matter, so some tail is periodic. In one period of length p let E contain the r occupied residues. No difference of two occupied positions equals a chosen d modulo p. Each zero lies a chosen distance after some one, so p≤(k+1)r.

Set ω=exp(2πi/p). Take a nonzero polynomial A(z)=Σ over e in E of aₑ zᵉ vanishing at ωʲ for j=0,…,r−2. This requires only r−1 homogeneous equations in r coefficients. Its degree is less than p, so it cannot vanish at all p roots.

Weight the p roots proportionally to |A(ωʲ)|². Orthogonality of roots of unity makes every selected moment zero, since a nonzero contribution would require a forbidden difference of occupied residues. The remaining consecutive roots have angular span at most 2π(p−r)/p. Rotate them to center the arc. The required radius is at most 1−r/p≤k/(k+1). The rotation only multiplies zero moments by phase factors.

This also defeats a deterministic adaptive observer restricted to these pairs. Follow its all-zero transcript for at most k requests. Construct one law canceling all those indices. Every slope now generates that transcript. For indices 1 and 6 the constructed radius is already 4/7, below the 2/3 threshold for 1 and 2. No claim is made that each specific index set attains its own smallest possible radius this way.

## Check against a known sign bound

The same obstruction follows from [Ismailov, Theorem 1.1](https://arxiv.org/pdf/2302.05308#page=3) by convex separation. If the origin were outside the convex hull of the moment curve on that closed arc, a real trigonometric polynomial on D would be strictly positive there. Its negative set would have normalized length strictly below 1/(k+1), by continuity at the endpoints. The periodic construction supplies a set of integers avoiding the forbidden differences with density at least 1/(k+1), contradicting the sign bound applied to the negative polynomial.

The second program also checks a finite version. On an N-point circle use a Hermitian circulant matrix whose eigenvalues sample that polynomial. The diagonal is zero and only offsets ±D can have entries. Greedily retain coordinates among the first N−max D positions avoiding these differences. The missing tail prevents wraparound. The quadratic form vanishes on that coordinate subspace, so both the nonpositive and nonnegative eigenvalue counts are at least its dimension. This test uses 255 sets. The constructive program checks 2,509 sets using numerical linear algebra. For large indices the period search and polynomial solve can be expensive. The mathematical count is an information bound.
