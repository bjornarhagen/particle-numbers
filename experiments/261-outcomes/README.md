# 261 · The entire distribution can still hide two turns

**Four well-chosen axes are necessary and sufficient** to tell whether the phase of a pure d orbital winds around one specified great circle, when the measurements include its normal. All axes are fixed in advance. The circle must avoid zeros. Each measurement supplies the exact probabilities for the five angular momentum outcomes m=−2,−1,0,1,2 on identically prepared copies.

[Study 255](../255-seven/) found a four-axis design using only the first and third moments. The [proof here](PLAN.md) constructs a pair of states for every choice of three axes including the specified normal. The five probabilities agree on each axis. One phase makes two turns and the other makes none.

## Try the three coordinate axes

Take the equator as the specified circle. Write D=x²−y², E=2xy and R=x²+y²−2z². Compare these two fields after dividing each by the same positive norm.

    f₊ = (R+D)/2 + E + i(R+2E)
    f₋ = (R+D)/2 − E + i(R+2E)

Here are the probabilities for **either** field. Divide each entry by 72.

| Axis | −2 | −1 | 0 | +1 | +2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| x | 10 | 20 | 12 | 20 | 10 |
| y | 13 | 20 | 6 | 20 | 13 |
| z | 13 | 0 | 30 | 0 | 29 |

On x and y the changing term is alone in a pair of modes. Its length stays the same. On z the two outer probabilities depend on the imaginary part of E's coefficient and its length. Both stay fixed.

On the equator each complex trace draws an ellipse twice. It crosses the real axis when sin(2θ)=−1/2. For f₊ the crossings are at ±√3/4. The ellipse surrounds zero, with the positive crossing directed upward. For f₋ the crossings are at 1±√3/4. Both lie to the right of zero. The windings are **+2 and 0**, with θ increasing from x toward y.

## Why rotating the two other axes cannot fix it

The two other axes span a plane if they are distinct. Repeating an axis adds no information.

* With a [tilted normal](PLAN.md#a-tilted-target), reflecting the orbital in the plane and conjugating it preserves the readings at **every axis in the plane**. The free parameters let the two states agree on the tilted axis too while changing whether its ellipse encloses zero.
* With a [perpendicular normal](PLAN.md#a-perpendicular-target), a separate pair of phases cancels the change in each probability. The coordinate example covers perpendicular extra axes.
* For [three coplanar axes](PLAN.md#a-coplanar-target), the probabilities depend linearly on a matrix of dot products. The proof builds a difference invisible to all the readings. A change of basis extends two chosen ellipses to actual states with that difference.

The result concerns worst cases for a single yes or no answer. [Amiet and Weigert](https://arxiv.org/abs/quant-ph/9809018) study generic pure states, [Hofmann and Takeuchi](https://arxiv.org/abs/quant-ph/0310003) study recovery of a full spin density matrix, and [Carmeli and coauthors](https://arxiv.org/abs/1504.01590) consider arbitrary orthonormal bases. We leave out adaptive directions, finite sample errors and designs omitting the specified normal.

## Exact checks

The two implementations agreed for all **50 geometries**. All **159 comparisons** matched at every one of the five outcomes. Every pair gave opposite strict discriminant signs. The analytic argument covers the continuous range of directions.

| Geometry | Constructions | Axis comparisons | Control |
| --- | ---: | ---: | --- |
| Tilted | 9 | 36 | K=0 left both states turning in all eight searches |
| Perpendicular | 5 | 15 | Z=1 spoiled agreement in all four cases requiring the extra phase |
| Coplanar | 36 | 108 | Dropping T spoiled agreement before normalization in every case |

The hardest tilted search, c²=1/100, required 25 doublings and 24 bisections within limits of 40 and 200. Two coplanar cases required the separate construction for e=0. No prediction missed.

[controls.csv](controls.csv) lists the parameters. Its p is c², m² or cot α in the three respective branches. The second cotangent is q. The e column precedes any sign change. [sectors.csv](sectors.csv) gives unnormalized differences in order 0,+1,−1,+2,−2. Axis 0 is the specified normal. Multiply each discriminant column by √rad. The states in each pair share one normalization. Discriminant magnitudes across different pairs use different scales.

Run `python run.py 261` and `python -B experiments/261-outcomes/check.py --details`. The [driver](outcomes.py) projects onto the five modes in rotated frames. The [checker](check.py) uses the axial component, the transverse projection and angular momentum directly. In the coplanar branch both test the difference of dot products and its restriction to the ellipse. Existence of the full states there uses the [basis extension](PLAN.md#a-coplanar-target).
