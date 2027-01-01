# The least final population for each length from three onwards

Experimental proof with finite integer checks · [Model and notation](WEIGHT_COST.md) · [Reduction](exact_cost.py) · [Second enumeration](cost_control.py)

**Under the four-species conditions of the [minimum-weight result](WEIGHT_COST.md), the smallest possible final population for every length k≥3 is**

    N*(k) = (3·6ᵏ + 7·2ᵏ + 11(−1)ᵏ)/21.

The six-weight table attains it simultaneously at every length. In particular, twelve letters cost **310,970,271 particles**. This counts the final packet. It is neither the number of pair interactions nor a bound on a conventional implementation using aggregated counts. The result assumes single-species letters, unbounded word recovery under one rule, and invisibility of the letter choice to all real arithmetic readings.

## Reduce to three counts

Use the notation X²=m+nX+rY and XY=a+bX+dY from the earlier proof. The quotient identifies A with B and keeps their combined count, so it determines the actual total. Every word of length k has the same total N(k). Starting from (1,0,0), apply

    (x,y,z) ↦ (my+az, x+ny+bz, ry+dz)

k times and add the three entries. Here x counts I, y counts A and B, and z counts C. Nonnegativity gives N(k)≥nᵏ⁻¹. Every basis product is nonempty by positivity and integer yields. Appending a letter never decreases the count. This justifies pruning a candidate if even a lower bound m+n(m+n+r) for N(3) exceeds the target at length k≥3. We also know N(k)≥Wᵏ⁻¹/(W−3) with W≥6.

## Lengths three to eight

For an answer no larger than N*(k) the bounds leave these finite tests.

| k | Maximum W | Minimum final population |
| ---: | ---: | ---: |
| 3 | 29 | 33 |
| 4 | 11 | 191 |
| 5 | 9 | 1,121 |
| 6 | 8 | 6,687 |
| 7 | 7 | 40,033 |
| 8 | 7 | 240,031 |

Loop over 3≤n<W and integer p<q with pq nonzero, |p|≠|q| and |p|+|q|≤n. Sorting p,q leaves the projected counts invariant. For 0≤m<W(W−n), use the earlier cubic identities for d, ra and rb. Keep nonnegative values and test the bounds on the two signed C readings. Each r must divide W²−nW−m, p²−np−m, q²−nq−m, ra and rb. Test all such positive r. This is a superset of all feasible tables. We never need to assume that every survivor lifts to a packet rule.

Only (W,p,q,n,m,r,a,b,d)=(6,−1,2,3,3,1,0,5,4) achieves or improves on the candidate in each row. A second program independently varies the weight of C and checks the products at all three scalar readings without using the cubic equations. The six-weight example establishes attainability. Uniqueness here concerns the projected coefficients tested, not the full table.

## Unlimited lengths

At W≥7 and k≥9 the lower bound 7ᵏ⁻¹/4 exceeds N*(k). Indeed (7/6)ᵏ>4(1+6/3ᵏ) at nine and the two sides move apart. At W=6 the finite conditions above without a length filter leave 21 candidates including the example. For each write

    N(k) = α 6ᵏ + β pᵏ + γ qᵏ.

This follows by applying the cubic relation for X to the powers and taking total counts. The three coefficients follow from N(0)=N(1)=1, N(2)=m+n+r. For instance α=(N(2)−p−q+pq)/((6−p)(6−q)). For the 20 alternatives the exact rational checks give |p|,|q|≤2, α>1/7 and

    (|β|+|γ|+18/21)/(α−1/7) ≤ 193.

Consequently 3ᵏ>193 suffices to separate the leading terms even against all smaller terms combined. This covers the required tail. The proof uses ordinary mathematics plus exhaustive small integer checks, without a proof assistant.
