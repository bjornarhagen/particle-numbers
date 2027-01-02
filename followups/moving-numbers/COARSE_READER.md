# The first failure occurs at weight fifty

Experimental · [Counting different products](OUTCOME_CLOCK.md) · [Verifier](coarse_reader.py) · [Control](compare_table.py)

**Two early derivatives of the first-loss probability look sufficient through weight 49. At 50 they give the same answer for two different packets.** Here both B and C occur initially, as they do when we add a balanced pair.

The check starts with a small independent description of what the observer sees. The verifier imports no table or simulator code. Its variables are light counts i,a and unordered heavy counts b≥c≥1. Write W=i+a+2H, H=b+c. The data are the positive slope magnitude d and the curvature s of the survival probability. The [contact model](OUTCOME_CLOCK.md) predicts

    K = W(W−1)/2−d = H(i+2H−1)
    d²−s = (i+3H−2) [H(H−1)/2+bc].

Try positive divisors H of K in range. Each fixes i and a. The second identity gives bc, which is possible precisely when the two resulting roots are positive integers. The code also runs forward from counts. For a first loss before an independent rate-q stop, the competing hazards are d for a drop, q for the stop, and the following hidden changes, each also increasing i and a by one.

| Change in (b,c) | Rate |
| --- | ---: |
| (−2,+1) | b(b−1)/2 |
| (+1,−2) | c(c−1)/2 |
| (−1,0) | bc |
| (0,−1) | bc |

The control constructs contact choices from actual table products. It checks 1,770 exact stopped probabilities through weight 18, as well as the derivatives and the counterexample. These are two calculations of the same proposed model. No independent external certification is claimed.

## What the enumeration missed until 50

The search includes 33,722 classes through weight 50. An exhaustive pass at each weight stops after the first failing weight.

| Counts (i,a,b,c) | d | Curvature | Third derivative | Drop before rate 1,000 |
| --- | ---: | ---: | ---: | ---: |
| (29,7,6,1) | 931 | 865,465 | −803,263,093 | 0.482308454 |
| (38,0,3,3) | 931 | 865,465 | −803,253,019 | 0.482307786 |

The hidden rates 27 and 24 differ. Their increments in d, respectively 48 and 54, give the same product 1,296. The third derivative separates this pair, though this example alone gives no proof that it always suffices. At the illustrated short exposure the probabilities differ by less than one part in a million. This illustrates the distinction between mathematical uniqueness and measurement precision.
