# Can the table itself suggest which encounters are faster?

Experimental · [All-contact model](UNFORCED_WEIGHT.md) · [Verifier](outcome_clock.py) · [Control](channel_counts.py)

**Give each distinct possible product of an unordered pair one unit clock.** Then the first visible weight loss alone has a distribution that identifies the packet up to exchanging B and C whenever there are at least two heavy particles. No printed rate for any particular pair is needed.

This is a choice of how to count channels. It makes no claim that distinct products always have equal physical rates. If both input orders get a half-rate clock even when the outputs agree, every pair instead has rate one. That control loses the split even with the full trajectory.

## Read the clocks off the table

There are two different products precisely for AB, AC and BC. The total rate for these pairs is two, with their order selected fairly. All other pairs have one product and rate one. Use the same consuming contacts and ordinary weight W as before. Define L=i+a, H=b+c. Before the first drop the visible rate d, invisible rate R and increment g in d after any invisible collision satisfy

    d = L(L−1)/2 + H(L+a)
    R = H(H−1)/2 + bc
    g = i+3H−2.

A hidden step adds one I and one A and reduces H by one. Write S(t) for the chance of no visible loss through time t. The no-loss generator applied twice to one gives −S′(0)=d and d²−S″(0)=gR.

## A constructive inverse using the late tail

Every hidden step strictly increases the total exit rate d+R. In BB the term bc falls by 2c−b+2≤2H−4. CC is symmetric. In a mixed pair it falls by at most H−1. The other part of R falls by H−1. Their sum is strictly below g for H≥2.

The exponential decay rate of S(t) at long times is therefore d+R at launch. Indeed no initial contact through time t gives a lower bound exp(−(d+R)t). Condition on the finite sequence of visited states up to the first drop. All holding times after the first have strictly larger rates, so their sum has a finite exponential moment at d+R. This gives a constant multiple of the same upper bound on survival. Equivalently one can apply an exponential bound at any rate just below d+R.

Now R follows by subtraction and g by division. Put K=W(W−1)/2−d. Then K=H(g+1−H). Take the smaller root for H because the other is i+2H−1>H. Finally i=g+2−3H, a=W−2H−i, bc=R−H(H−1)/2. Their sum and product give the unordered heavy counts.

The verifier checks every allowed hidden transition out of 1,188 packets and uses the initial exit rate as the ideal tail coefficient. The control obtains the slope and curvature separately and compares the ordinary order-counting case with the earlier equal-rate model. Exact tails are difficult to observe. This is an identification proof and makes no finite trial claim.
