# How small can the chance of returning to one be?

Experimental · [Exact count criterion](RING_UNIQUE_COUNT.md) · [Verifier](ring_count_stability.py) · [Control](ring_count_stability_check.py)

For exact uniqueness an arbitrarily small chance of returning to the identity E can suffice. Does an approximate reading have to be close to ordinary count too? **The size of the chance now matters.**

Let c be a nonnegative real linear reading with c(E) = 1. For each named pair require an absolute multiplication error at most ε < 1/4.

    |c(i)c(j) − Σₖ Tᵢⱼ(k)c(k)| ≤ ε.

Let ρ be the smallest, over starting names i, of the best chance over partners j of returning E. A sufficient condition is

    ρ(1−2ε) > ε(1+2ε).

Then every c(i) differs from 1 by at most ε/(1−2ε). At ε = 0.01 the [five-name](RING_HIDDEN_FAMILY.md) and [ten-name](RING_POSITIVE.md) examples both qualify. Their return floors are 17/120 and 3/140. Each reading is within 1/98 of one on every name. This is a bound on an arithmetic residual, without assuming a particular statistical procedure for estimating that residual.

## Proof

Let M and m be the largest and smallest readings. The maximizing square gives M² ≤ M + ε, hence M ≤ 1+ε. The minimizing square gives m(1−m) ≤ ε. If m ≤ 1/2 this forces m ≤ 2ε. Choose its best partner. The expected reading is at least m+ρ(1−m), whereas the product of the readings is at most m(1+ε). Thus ρ(1−m) ≤ ε(1+m), contradicting the sufficient condition. Therefore m > 1/2 and m ≥ 1−2ε. Substituting back gives 1−m ≤ ε/(1−2ε).

## A rare event defeats a uniform guarantee

Use just E and x. Let xx return E with probability p and x otherwise. This is associative with unit E. For every p > 0 count is the unique nonnegative exact reading. But setting c(x)=0 misses by just p on xx and by zero elsewhere, despite giving the largest possible downward error on x.

At p = 1/1,000,000 it takes **4,605,168 independent xx draws** to have at least a 99% chance of seeing one return. The no-return probability is (1−p)ⁿ. The verifier bounds −log(1−p) between p+p²/2 and p+p²/(2(1−p)) and checks the two neighboring integers. This is a chance of observing a return under the stated p. A run with no returns cannot prove that the chance is zero.
