# Reverse two products to test a relation between histories

Experimental application of a classical word result · [Pure letters](WEIGHT_COST.md) · [Composite letters](COMPOSITE_INPUTS.md) · [Product tests](order_test.py) · [Period check](primitive_words.py)

**For two equal-length words in the same complete writer, the packets commute exactly when the words match.** At different lengths, commutation instead detects repetitions of the same shorter pattern. No new reaction is needed to form either product. Testing equality of the results is still a distinct operation.

For either writer let P(s) be the packet of a nonempty word s. Associativity gives P(s)P(t)=P(st). The scalar weight determines length and the hidden difference determines the letters, so two packets agree exactly when their full strings agree. Thus the two products agree exactly when st=ts.

The [classical commutation criterion for words](https://www.i2m.univ-amu.fr/wiki/Combinatorics-on-Words-seminar/_media/seminar2021%3A20211122gabric.pdf#page=6) says this happens precisely for powers of a common nonempty word. If the lengths are equal, compare the initial blocks. Otherwise the shorter must be a prefix of the longer. Cancel that prefix and repeat with the shorter and the remainder. The lengths decrease and the last common block generates both inputs. The converse follows by concatenating copies.

Consequently LR and LRLR commute, even though they are different messages. At lengths i,j there are exactly 2^gcd(i,j) commuting ordered pairs. Every such pair is determined by its common initial block of length gcd(i,j), and every block of that length works.

## Which observer can see it?

For packets x,y, reversing the product preserves all three arithmetic readings. Only h changes. Its signed difference between xy and yx is

    (u(x)−v(x)) h(y) − (u(y)−v(y)) h(x).

At equal lengths n in the [six-weight table](WEIGHT_COST.md), this is ((−1)ⁿ−2ⁿ) times the difference h(y)−h(x). Equal packets therefore agree and unequal ones separate by a larger absolute count. The products themselves now have length 2n, so the physical population grows much faster than the signal. Comparing exact counts or using a [pairing device](MATCHED_PAIRS.md) remains necessary under this access model. The [random-label bound](OBSERVER_LIMIT.md) explains the cost of relying on a sampled split.

The direct program tests all pairs through length six in each writer. The second calculation finds primitive periods independently through length seven. Ordinary string comparison or finding a period is a much simpler conventional implementation.
