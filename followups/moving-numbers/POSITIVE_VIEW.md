# When the rules themselves determine how to count

Experimental application of an established theorem · [Collision census](BLIND_TABLES.md) · [Fit](positive_view.py) · [Counterexample](positive_controls.py) · [Dynamical reading](MIXING_READER.md)

**An associative mixing rule with nonnegative yields forces one way to assign nonnegative arithmetic values to the species once the unit counts as one.** A rival who accepts signed values can sometimes read the same packet differently. Positivity is a choice of what counts as a reading.

This is an application of [Etingof and collaborators, Tensor Categories lecture notes, Proposition 1.45.5](https://www-math.mit.edu/~etingof/tenscat.pdf#page=80), the Frobenius–Perron dimension of a finite transitive nonnegative ring. The proof below needs mixing by a pooled left partner only. It also works for real nonnegative coefficients.

## A short argument

Use finitely many species including the identity I. Pool packets by addition. Extend a nonnegative collision table by bilinearity. Require associativity and let L be left multiplication by the packet containing one of every species. Assume the matrix of L is strictly positive. The same proof works for an irreducible L by the Perron–Frobenius theorem.

Take a strictly positive eigenpacket r for the largest positive eigenvalue of L. Its eigenspace is one-dimensional. By associativity every right multiplication commutes with L. Thus for any packet x,

    r x = w(x) r.

The coefficient w is linear, w(I)=1 and w(xy)=w(x)w(y). Every species X has w(X)>0 because even the positive amount of I in r gives a contribution to rX. No scalar list was used to obtain r.

Any nonnegative additive reading on nonnegative real packets is linear on that cone. On each ray additivity gives monotonicity and agreement first at rational multiples, then at every nonnegative multiple by approximation. For integer packets use additivity on the basis and extend the resulting weights to real coefficients. If a competing normalized nonnegative reading v preserves multiplication it has v(r)>0. Applying it to rX gives v(X)=w(X). This proves uniqueness. The argument leaves room for signed readings that vanish on r.

## Why a square root appears

One survivor of the [binary search](BLIND_TABLES.md) has AA=I, AB=BA=B and BB=I+A. A must have positive weight one, and B must have weight √2. Thus a packet containing two B particles and an A reads 1+2√2. The negative root also preserves both operations, but gives a negative reading to B. The verifier infers the weights for all thirteen survivors without an initial guess and checks all 117 basis products. The audit verifies both square-root readings symbolically as pairs of integers.

## Break one assumption

* Keep mixing and take AA=BB=I, AB=BA=A+B. Both positive weights must be one by the squares, contradicting the mixed product. Even the best nonnegative weights x,y have maximum absolute basis error at least 3/4. If both square errors are smaller, then 1/2<x,y<√(7/4)<3/2. The mixed error is |1−(x−1)(y−1)|>3/4. Setting x=y=1/2 attains the bound.
* Keep associativity without mixing and set AA=A with just I,A. Both weights zero and one on A work as nonnegative readings.

The construction gives a number system with a specified addition, a bilinear product, an identity and an order. It does not explain the origin of those operations. The [next test](TABLE_CHANGES.md) changes the internal rules without conditioning on a preferred answer.
