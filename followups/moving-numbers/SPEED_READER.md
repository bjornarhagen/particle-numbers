# Keep three readings and change how they are used near zero

Experimental · [Direct obstruction](SPEED_LIMIT.md) · [Minimum count](ROLE_LIMIT.md) · [Noise tests](speed_reader.py) · [Skew controls](speed_errors.py)

**The same three scalar channels suffice even with an unknown speed variation.** One is the ordinary product, one tells us which regime is safe and the third uses the gap between the original lobes. A continuous decoder avoids dividing by a small measured number. All three readings are fixed in advance.

## A wider class of motions

Take the [three-position stock](ONE_STOCK.md) X. Let S and Y be any pair independent of X with mean S=a, mean Y=0 and |S|≤1.5|a|. Dependence between S and Y is allowed. Observe u=X+S and v=Y+bu. This includes S=a(1+δY) for Y=±1 and |δ|≤1/2. Read

    A = mean u = a,     P = mean v = ab,     T = mean ℓ(u)v.

Use ℓ=−1 below 7/16 and ℓ=3 above 9/16. Join the plateaus continuously. The code uses a quintic with matching first and second derivatives at the joins.

When |S|≤7/16 the label equals −1 on X=−1/2 and X=0, and 3 on X=1. Thus mean ℓ=0 and mean ℓX=1. Independence makes the terms involving Y and S cancel. The third reading is exactly b, even for a=0. For larger shifts T may be wrong. At 1 × 0 with δ=1/2 it gives 5/4.

## A decoder with a sharp noise bound

Write x,p,t for the three received scalars, each within η≤1/32 of its true mean. Put r=|x|.

| Region | Return |
| --- | --- |
| r≤1/8 | t |
| 1/8<r<1/4 | (1−w)t+w p/x with w=8r−1 |
| r≥1/4 | p/x |

When r≤1/4 we have |S|≤1.5(1/4+1/32)=27/64<7/16, so the third reading is safe. The division error is bounded by (1+|b|)η/r. In the overlap the error in units of η is at most (1−w)+w(1+|b|)/r. Its derivative is −8+(1+|b|)/r²>0. Consequently for |b|≤B,

    |decoded second input − b| ≤ 4(1+B)η.

This is sharp for this decoder. Take b=B, a=1/4+η, x=1/4 and p=ab+η. The exact checks reach error one at B=7 and η=1/32. For the same maximum strength and η=0.01 the bound is 0.32. Raw division can amplify an error of 0.01 to 100 at a=1/10000.

The checks cover 6,120 corners of error boxes and 500 independent tests with unequal vertical populations and correlated shifts. The proof covers all admissible values. These are errors in the reported **means**. Mislabeling lobes, unknown changes of mass, clipping and noise before the nonlinear reading require separate budgets. The bound does not remove arithmetic from the observer. It uses the extra channel precisely where the ordinary product becomes uninformative about the second factor.
