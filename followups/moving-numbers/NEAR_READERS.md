# A false second arithmetic view can pass every local test

Experimental · [Two-coordinate slope](TWIN_SLOPE.md) · [Ratio contrast](ONE_RATIO.md) · [Exact checks](near_readers.py) · [Small cubes](cube_readers.py) · [Changed feedback](SPLIT_READERS.md)

**A reading of one quarter can pass every addition and multiplication test to within one millionth in a system where its only exact arithmetic value is zero.** This is a constructed example. The discrepancy persists over the entire stated input cube.

## A finite list of coefficients

Extend the [two-coordinate derivative packet](TWIN_SLOPE.md) to m≥2 real coefficients. Write the vector as a polynomial in a symbol e with eᵐ=0. Add coefficients and multiply by ordinary convolution, discarding degrees m and above. The zeroth coefficient returns ordinary arithmetic. The other entries can, for example, store successive Taylor coefficients in a polynomial calculation. This is a conventional truncated polynomial algebra.

Consider any real reader F with F(1)=1. Test both operations with absolute tolerance ε whenever inputs and result have every coefficient in [−1,1]. No continuity or linearity of F is assumed. An exact reader on this cube must give zero on e. Indeed, repeated multiplication up to eᵐ stays in range and forces F(e)ᵐ=F(0)=0. The [scalar argument](ONE_RATIO.md) fixes the reader on constants, then products and additions of monomials determine it everywhere.

## How much can an approximate reader disagree?

Put t=F(e). Testing zero plus zero gives |F(0)|≤ε. Testing successive powers through eᵐ yields

    |t|ᵐ ≤ ε [1+Σ from j=0 to m−2 of |t|ʲ].

For mε<1, a value |t|≥1 would imply |t|²≤mε. Hence |t|≤(mε)^(1/m). For fixed m, every coefficient vector has reading within Oₘ(ε^(1/m)) of its constant. The scalar result gives O(ε) error on constants. Repeated multiplication bounds F(eʲ)−tʲ by (j−1)ε for j≥1. Multiply each basis power by its scalar and add the m terms. All intermediate vectors remain inside the cube.

The exponent cannot be improved uniformly. Take the fixed reader that evaluates the stored polynomial at any small positive t. It preserves addition exactly. On multiplication the only missing terms are the discarded high degrees. Over every pair of input cubes, even before requiring the output in range, its absolute error is at most

    Σ from j=0 to m−2 of (m−1−j) t^(m+j) ≤ m tᵐ/(1−t).

For sufficiently small ε at fixed m choose t=(ε/(2m))^(1/m)≤1/2. This reading passes yet gives t on e. At m=12 and t=1/4 the finite sum is about 0.0000008477. The exact value at e remains zero. The powers of a hidden coordinate can become invisible long before that coordinate itself does.

The exact rational program checks these bounds and the independent program enumerates all pairs from small three-level cubes. The estimate is about absolute errors in local gate identities. It controls neither the precision of every physical coefficient nor the [error on a whole program](CHAIN_TEST.md).
