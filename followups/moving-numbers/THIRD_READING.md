# Three early measurements of the first loss suffice

Experimental theorem for the [distinct-product clocks](OUTCOME_CLOCK.md) · [Two-measurement failure](COARSE_READER.md) · [Verifier](third_reading.py) · [Control](check_drift.py)

**Knowing W and the first three derivatives of the first-loss survival probability at zero determines the packet up to exchanging B and C when H=b+c≥2.** This permits an empty B or C group. It eliminates the late-tail measurement. The derivatives refer to a distribution of repeated trials.

Let d=−S′(0), Q=d²−S″(0), K=W(W−1)/2−d. For H≥2 the [earlier calculation](COARSE_READER.md) gives

    K=H(i+2H−1),   g=i+3H−2,   R=H(H−1)/2+bc,   Q=gR>0.

Fixing H now determines i,a and bc. Thus only different heavy totals could remain ambiguous.

## What the third derivative adds

For the generator of hidden transitions alone, the rate-weighted change in R is −R−(9H/2−7)bc. Expand the four rates in the [independent aggregate calculation](COARSE_READER.md) to get this identity. At each hidden jump d increases by g and g decreases by two. Applying the hidden generator minus the current visible rate to d²−gR gives

    T = S‴(0)+d³−3dQ = Qg + (g−2)[R+(9H/2−7)bc] + 2R².

At fixed W,d,Q the value T strictly decreases between feasible heavy counts, as proved below. So a finite scan over H recovers the input.

## Proof for H at least four

Suppose two feasible heavy counts share K and Q. Interpolate with real x between them, writing

    g=K/x+x−1,    R=Q/g,    B=R−x(x−1)/2,
    D=B/R,       F=1+(9x/2−7)D.

Here B denotes the interpolated product bc. Since K≥x(2x−1) at the larger endpoint it holds throughout. Thus g≥3x−2 and g′≤−1+1/x. Also

    R′/R = 1/x − (2x−1)/(xg) < 1/x.

So R/x decreases. At the left endpoint bc≤x²/4, giving R≤x(3x−2)/4 there and hence throughout. It follows that B′≤−x/4. Nonnegativity of B at the right endpoint gives B≥0 throughout. Consequently

    0≤D≤x/(3x−2),
    D′=−(1−D)[1/(x−1)+(2x−1)/(xg)],
    F′≤(14−9x/2)/(3x−2)<0    for x≥4.

Differentiate T/Q=g+(1−2/g)F+2Q/g². The result is at most g′(1−4R/g²)<0, since g²≥(3x−2)²>x(3x−2)≥4R. No two candidates on this interval tie.

## The small counts

The same strict decrease of R/x holds from x=2. At H=2 the largest R/H is 1, at most the smallest for H=3. At H=3 the maximum is 5/3, below the minimum for H≥5. The only possible smaller-to-larger tie left is H=3, R=5 versus H=4, R=6. Equality of Q gives K=48, g=18 and 15 respectively. The two values of T/Q are 979/45 and 50/3, different. This covers the boundary without requiring stock.

With both heavy types required, the [earlier example](COARSE_READER.md) at weight 50 proves two derivatives can fail. Allowing an empty group, the first failure is already at weight 17. A scan of 610,350 classes with H≥2 through weight 100 finds 294 repeats of the earlier pair of derivatives. The third resolves all of them. The separate table test checks the drift and third derivative on 1,296 packets. Neither scan is the proof.

If H=1, Q=0 and K=i+1 already identifies the light split. If H=0, Q=K=0 and pure light splits are indistinguishable. An extra preparation is needed for unrestricted inputs.
