# A random launch can be fair once and biased twice

Experimental dynamics · [Contact model](PAIR_COVERAGE.md) · [All small schedules](reused_phase.py) · [Species-level replay](phase_packets.py) · [Repair](CONTACT_CURE.md)

**The first multiplication can give exactly the right total on every run. Feeding its output to the next multiplication can give exactly the wrong answer on every run.** A shared launch position causes the error even with an associative local law.

Shift the [n-contact schedule](PAIR_COVERAGE.md) by a uniformly random starting position R. Each displacement now has expected multiplicity one. Thus for any fixed input fields, the expected total is their correct product. This does not guarantee that an intermediate field is independent of the phase.

## A test that fails without sampling noise

Measure packets by any fixed local arithmetic reading. Put one I at every site of X. In Y and Z replace the I at site zero by a particle worth r. Write d=r−1 and m for the unshifted multiplicities. The desired total is n(n+d)².

After XY, site i reads n+d m(−i−R). The sum is n(n+d), exact for every R. Reuse R on the next contact with Z. The second gate multiplies each local reading by that very same factor. Thus

    total for (XY)Z = n(n+d)² + d² Σⱼ (m(j)−1)².

The excess is deterministic. An independent phase for the next gate instead gives the correct conditional mean. The other grouping X(YZ) with a shared phase has the correct mean for these inputs because the uniform X makes the last total exactly n times the sum from YZ. These comparisons refer to the site-aggregated scalar. They do not imply the same final packet distribution.

At four sites visit offsets 0,0,1,2. The [associative four-species law](WHOLE_WORD.md) with r=7 gives 472 instead of 400. The observed total packet is (62,32,6,18). The [golden-ratio law](HIDDEN_ORDER.md) gives (44,20,6), reading 44+26φ instead of 40+28φ. The difference is 4−2φ, positive. The effect does not require a failure of local associativity.

The scalar program examines every one of the 174 offset multisets for two through five sites with r=2, including 3,812 phase pairs. The separate simulation moves and emits whole packets using the two specified tables. A fresh phase is a resource. The [next test](CONTACT_CURE.md) asks how much coordination is sufficient.
