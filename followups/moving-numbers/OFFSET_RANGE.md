# How far can the lobes overlap?

Experimental · [Near-zero reader](SPEED_READER.md) · [Construction](offset_range.py) · [Exact independent solve](offset_rank.py)

**The hidden input can be recovered even after the original lobe bands overlap. At a shift radius of 3/4 two different inputs can give exactly the same entire cloud.** This sharp threshold is for a reader that must also reject arbitrary vertical bias. It depends on the chosen stock. It is not the threshold for a known centered vertical distribution.

## What can move

Start with the independent [horizontal stock](ONE_STOCK.md) X and allow an arbitrary pair (S,Y), with |S|≤R and finite mean absolute Y. Read u=X+S and v=Y+bu. Here even the mean of Y may be unknown. Ask for b for every such pair. No knowledge of the overall horizontal mean is supplied.

At R=3/4 let X′ be an independent copy of X. Compare two preparations.

| Intrinsic horizontal coordinate | S | Y | b |
| --- | --- | --- | ---: |
| X | X′−1/4 | X′ | 0 |
| X′ | X−1/4 | 1/4−X | 1 |

Both produce exactly u=X+X′−1/4 and v=X′, including all correlations. Each uses offsets of magnitude at most 3/4. Even observing the whole joint distribution of u,v cannot distinguish them. Their original vertical means differ. If both means must be zero, using shift zero in place of −1/4 and Y=−X on the second row gives an ambiguity at R=1. No minimality claim for centered vertical means follows from the first example.

## Attain every smaller radius

Seek one reading mean f(u)v. It suffices, and for this form is necessary, that for every |t|≤R

    mean f(t+X)=0,      mean X f(t+X)=1.

The first identity cancels Y and the added translation pointwise in (S,Y). Both equations hold together even where one cannot tell which lobe a sample came from.

For R below 1/2 use the construction at 1/2. For 1/2≤R<3/4 let J=[−R−1/2,R−3/2]. Make f constant on each of the following six intervals.

| Interval | J | J+1/2 | J+1 | J+3/2 | J+2 | J+5/2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 f | −8 | −4 | −16 | 20 | 24 | 12 |

Join the successive values by straight lines. Continue constantly outside. To see why, take any t in [−R,R−1] and apply the two identities at t,t+1/2,t+1. The six unknowns are f at t−1/2 through t+2 in steps of 1/2. Each row requires twice its first value plus the second and fourth to vanish, and the fourth minus the first to equal four. These six linear equations uniquely give the table. Between the forced intervals the same identities hold by linear interpolation since all three arguments cross equal gaps together. This covers [−R,R]. The verifier checks all breakpoints with rational arithmetic.

## A sharp cost before the failure

Within this form of reader the smallest possible peak magnitude of f is 24/7 and the least Lipschitz constant for 1/2≤R<3/4 is

    (36/7) / (3/2−2R).

The jump from −16/7 to 20/7 must fit into a gap of width 3/2−2R. Straight interpolation attains the lower bound. Position errors therefore become expensive before exact identification fails. At R=0.7 the slope is about 51.4. At R=0.749 it is about 2,571.4. All these numbers change with the stock dimensions. Outside the specified class of linear-in-v kernels the two-cloud collision still applies.
