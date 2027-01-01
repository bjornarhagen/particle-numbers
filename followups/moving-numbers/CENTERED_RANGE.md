# One reading, two readings, then even the entire cloud fails

Experimental · [Arbitrary bias](OFFSET_RANGE.md) · [Two weights](centered_range.py) · [Full collision](centered_collision.py) · [Stock](ONE_STOCK.md)

**Knowing only that the vertical offsets average to zero changes what can be recovered.** The following thresholds concern the second input b. The observer receives the joint distribution of the final coordinates or specified means of that distribution. It gets no initial labels.

| Bound R on horizontal shift | Universal recovery of b |
| --- | --- |
| 0≤R≤3/4 | One fixed mean can equal b directly |
| 3/4<R<1 | Two means and a division suffice. One fixed direct mean cannot equal b |
| R≥1 | Identical whole clouds can have different b |

The middle line first excludes a direct mean. The argument below also excludes a single continuous scalar mean followed by arbitrary decoding. These thresholds are for one chosen stock, in its units.

## Conditions

Use X at −1/2, 0 and 1 with weights 1/2, 1/4 and 1/4. Take X independent of a pair (S,Y), with |S|≤R, mean Y=0 and finite mean absolute Y. Shifts and heights can be arbitrarily correlated. The final coordinates are u=X+S and v=Y+bu. We do not know the mean of S. Ordinary mean v is b times mean S.

## Build the two readings

Work first with 3/4≤R<1. We will find a continuous weight w such that for every |t|≤R,

    mean over X of w(t+X) = −1,
    mean over X of (t+X)w(t+X) ≥ 1−R.

Then D=mean u w(u)≥1−R. The other reading N=mean v w(u) equals bD because mean Y=0. The decoder is N/D. With both reported means in error by at most η<1−R, its error is at most (1+|b|)η/(1−R−η).

Write w=f−1. Choose any t between −R and R−3/2. For the four consecutive shifts t+j/2, j=0,…,3, prescribe zero mean f and mean X f equal to

    gⱼ = t+j/2+1−R      for j=0,1,2,
    g₃ = −2g₀−g₁.

These give the desired inequality since g₃−(t+3/2+1−R)=4(R−3/2−t)≥0. For the seven positions t+(j−1)/2 set

    f₀=(−10g₀+3g₁−g₂)/7,    f₁=−3f₀−4g₀,    f₂=−3f₁−4g₁,
    fⱼ₊₃=−2fⱼ−fⱼ₊₁          for j=0,…,3.

Substitution gives fⱼ₊₃−fⱼ=4gⱼ, exactly the required first moment. As t varies these seven bins trace disjoint intervals of width 2R−3/2<1/2. Interpolate linearly across the gaps and continue constantly outside. Each gap between the four shift intervals makes the three stock positions interpolate in parallel. The zero mean and linear inequality are therefore preserved. The verifier checks all breakpoints exactly.

At R=3/4 the inequality is an equality throughout. D=1/4, so 4N alone returns b directly, also for all smaller radii. Compared with [arbitrary vertical bias](OFFSET_RANGE.md), centering admits the endpoint and a wider two-reading region.

## Why a single direct average fails above 3/4

For fixed b and a candidate kernel F put H(t,y)=mean over X of F(t+X,y+b(t+X)). If the overall mean must always be b, then H(t,0)=b. Using a two-point mixture with one positive height and one negative height chosen to give mean zero forces

    H(t,y) = b + cᵦ y

for all t,y. Indeed the ratios (H−b)/y at opposite heights must agree even when the shifts differ. This also tells us the expectation on a test with nonzero mean Y.

Take an independent X′ with the same stock. For every d in [1−R,R−1/2] there are two ways to produce the very same pair (X+X′−d,X′). At b=0 use horizontal base X, shift X′−d and height X′. At b=1 use base X′, shift X−d and height d−X. Their expected readings must agree, so 0=1+c₁ d. When R>3/4 the interval contains two different d, impossible.

Even an arbitrary decoder of a single continuous mean cannot fix this. For each b the attainable mean values form an interval by mixing preparations. Different b require disjoint intervals. If two preparations gave distinct means at one b, continuity for those finite preparations would give overlapping intervals for nearby b. Hence the mean on finite preparations must equal one injective function of b alone. Replacing b by this function on the right side of the two-height argument forces its values at zero and one to coincide.

## Why two readings also have a limit

For R≥1 take d=0. Both preparations above now have centered heights, and give the same full cloud. The check compares all 16 equally weighted cases, retaining multiplicities. No number of extra measurements of these final two coordinates can recover b universally. A record kept before the motions or an extra label would change the available information.

The cost appears earlier than the collision. At R=0.99 the two-mean denominator can be as small as 0.01. This is a guarantee for the specified normalization, not an optimum over all possible ways of measuring a cloud.
