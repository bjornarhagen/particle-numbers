# Three arithmetic views and one place for order

Experimental · [Minimum size](ORDER_OBSTRUCTION.md) · [Coordinate checks](three_readings.py) · [Extract the readings](trace_readings.py) · [Full history](WHOLE_WORD.md)

**At four species, the assumptions that permit order while preserving grouping force a specific structure over the reals.** Three coordinates obey ordinary addition and multiplication separately. One more coordinate is enough to describe everything they lose. It can remember little or a great deal, depending on the table.

Assume nonnegative yields, one identity, one-step mixing on both sides, associativity and at least one noncommuting pair. Extend the table bilinearly to real coefficients. A reading here is an additive, multiplicative map to the reals sending I to one. On integer packets it extends by its species weights. On the real algebra it fixes all scalar multiples of the identity numerically, since a unital real field endomorphism preserves squares and order and fixes rationals. Hence it is real-linear.

## The multiplication rule in other coordinates

There is a real invertible change of coordinates x ↦ (w,u,v,h). In these coordinates addition is componentwise, and

    w(xy) = w(x) w(y)         u(xy) = u(x) u(y)
    v(xy) = v(x) v(y)         h(xy) = u(x) h(y) + h(x) v(y).

Equivalently this is a scalar and a two-by-two upper triangular matrix with diagonal u,v and upper entry h. There are exactly three real readings. The three diagonal basis idempotents are mutually orthogonal and sum to the unit, so just one can read as one. The off-diagonal basis element squares to zero, hence reads as zero. Only w is positive by [Perron uniqueness](POSITIVE_VIEW.md).

## Proof of the structure

1. The positive reading w provides a strictly positive packet r satisfying rx=w(x)r, normalized to w(r)=1, by the [pooled bath argument](POSITIVE_VIEW.md). Applying the same argument to the opposite product gives s with xs=w(x)s and w(s)=1. Uniqueness gives the same w. Thus rs=r=s. This central idempotent splits off the scalar factor. Its complement K=ker w is a three-dimensional noncommutative algebra with identity e=I−r.
2. The classification by [Kobayashi, Shirayanagi, Takahasi and Tsukada, §4, table (26)](https://arxiv.org/pdf/1903.01623#page=9) contains precisely this noncommutative unital case. Here is a direct argument. In a basis e,f,g of K, every commutator [x,y]=xy−yx is a multiple of D=[f,g]≠0. D cannot be scalar since the trace of the commutator of the two left multiplication matrices is zero. Writing D=ae+bf+cg gives [f,D]=cD and [g,D]=−bD. Choose X with [X,D]=D. Then e,X,D form a basis.
3. From [X,D²]=2D² we get D² in the line spanned by D and therefore D²=0, since the eigenvalues two and one differ. Also [X,XD]=XD, so XD=tD and DX=(t−1)D. Since X² commutes with X it is a combination of e and X. Its monic quadratic relation has roots t and t−1 by multiplying D on either side. Thus E=X−(t−1)e satisfies E²=E, ED=D, DE=0. These are exactly the upper triangular matrices with E the first diagonal unit and D the upper entry.

For integer tables take D to be a primitive integer vector on the commutator line. Then xD=u(x)D and Dx=v(x)D force integer u,v on integer packets. The trace of left multiplication is w+2u+v, so w is also integer-valued. This follows from the algebra and the integral basis, even though the decomposition used real coordinates.

## Small example

On the [binary table](ORDER_OBSTRUCTION.md), take

    w = I + A + 2B + 2C       u = I − A
    v = I + A − B − C         h = B − C

where each symbol means its count. The determinant is −12. For a word with q≥1 letters drawn from B,C and all others I,A, w=2ᑫ, u=0, v=(−1)ᑫ. The first B or C contributes its sign to h, flipped once for each preceding A and once per later B or C. Later signs are lost because u has become zero. At fixed q≥1 both signs occur. When q=0 the parity of A remains. Thus there are 2n+2 possible packets at length n≥1, or 2n+1 without I. The second program recovers all three readings directly from a commutator and traces.

The algebraic form is standard. The [next experiment](WHOLE_WORD.md) changes the integer table to see how much one off-diagonal entry can retain. The coordinate transform need not preserve nonnegative counts in reverse.
