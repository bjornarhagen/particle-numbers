# Can the positive reading recover a word and the setting that wrote it?

Experimental specialization · [Word family](IDENTITY_SWEEP.md) · [General reader](ONE_VIEW.md) · [Verifier](history_readback.py) · [Control](word_counterexample.py)

**Three experiments suffice for words with unknown integer t≥2. At a supplied t two suffice.** The empty word I carries no information about t. No claim of a three-chamber minimum is needed.

Use the binary table with L=tI+B and R=tI+C. At length n the ordinary reading is W=(t+2)ⁿ. In each chamber start at 2P+I and enable only BB and II as in the general reader. Choose P=X, AX, CX respectively. The final decreases are

    l=2i+b       r=2a+c       k=3(b+c).

The third follows directly from CX. Thus l+r+k=2W. Wait until this sum is reached. A case where the first two alone are ambiguous is shown below.

## Reading the setting and word

The third decrease gives v=W−k=(t−1)ⁿ. For W>1, any possible length m has a candidate base d=W^(1/m)≥4. The ratio v/W would be (1−3/d)^m. As m increases the base d falls, so the factor inside the power decreases strictly and lies between zero and one. The larger exponent reduces it further. At most one length works. The verifier tests integer powers exactly by binary search. The setting is d−2.

Now u=tⁿ and b−c=l−r−2u. This gives the [word decoder](IDENTITY_SWEEP.md) its positional record. These are calculations on the observed weight decreases. No separate signed sensor was supplied.

At known t the initial W already determines n. Then l+r=W+(t−1)ⁿ is a known stopping target for the first two chambers. A single chamber with only unit decreases cannot distinguish even two different words of a given positive length under unbounded delays. Its shorter record is a prefix of its longer one.

| Word at t=2 | Initial W | l | r | k |
| --- | ---: | ---: | ---: | ---: |
| LL | 16 | 14 | 3 | 15 |
| LR | 16 | 12 | 5 | 15 |
| RL | 16 | 13 | 4 | 15 |
| RR | 16 | 11 | 6 | 15 |

## Why retain the third experiment?

At t=14 the word LLLLL gives W=1,048,576 and decreases (1,331,024, 88,845, 677,283). At t=30 the word RRRR gives the same W and (1,636,569, 119,288, 341,295). Both of the first two numbers can be reached by the second case while it is still running. The third reverses the order. The control verifies this counterexample using literal products. The main check recovers 5,621 word and setting cases including empty words.

This recovers the written string under a promise about the writer. It does not distinguish different parenthesizations of the same string or derive a unique history for an arbitrary packet.
