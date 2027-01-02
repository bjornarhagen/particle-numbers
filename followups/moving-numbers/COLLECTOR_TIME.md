# How long does it take for one signal to reach the top?

Experimental timing comparison · [Detector](TWO_COPIES.md) · [Earlier timing model](ONE_VIEW_TIME.md) · [Verifier](collector_time.py) · [Control](gate_geometry.py)

Use M=2^h slots with h≥1. The following two idealizations have exactly M−1 carries. They can have very different times. They also require different space and connectivity.

## One well-mixed vessel per level

Start all M unit identities together. Level j has volume Vⱼ and each unordered pair there meets at rate κ/Vⱼ. This uses the usual [stochastic combination count](https://pmc.ncbi.nlm.nih.gov/articles/PMC2693469/). Transport to the next level is immediate. There are no fresh charges after launch.

    Σ Vⱼ/κ ≤ mean finish time ≤ 2 Σ Vⱼ/κ.

Once a level gets its last input it has a positive even count. It has to clear before the next level gets its own last input. The final pair alone waits Vⱼ/κ in expectation. The entire remaining wait is bounded by the sum of Vⱼ/[κ choose(2k,2)] for positive k. Even including all integer counts from two upward gives 2Vⱼ/κ by telescoping. Summing the nonoverlapping final clearing intervals proves both bounds.

With Vⱼ=vM/2^j total working volume is v(2M−2) and mean time grows linearly. Giving every level volume vM instead costs vMh and the mean grows as Mh. With κ=v=1 at M=64 exact state recursion gives means 150.54 and 412.99 respectively.

## Separate gates on a square

Instead give each input slot its own two copies and local output rooms. Light and blank slots have their unit immediately. Each heavy slot takes one independent rate-one exponential wait to release it. A dedicated gate for each pair waits for both children and adds an independent rate-one exponential wait. The tree spends M−1 gate locations. There is no shared dilute final pair.

For M=4^k place slots on a square grid of pitch d. Join horizontal neighbours at their midpoints, then vertical neighbours at theirs. Repeat at twice the spacing. Every root path has length d(√M−1). Total edge length, counting multiplicity, is 3d(M−√M)/2. With transit speed u and ideal separate channels, every path gets the same added delay d(√M−1)/u. This ignores congestion, routing to the output rooms and the time to copy and load the sample.

For reaction time T alone, each path contains at most h+1 exponential waits. For 0<θ<1 an exponential moment and union bound give

    Pr(T>s) ≤ M exp(−θs) (1−θ)^(−h−1).

Shared path segments do not invalidate this bound. At M=4096 with θ=0.625 the resulting 99% upper bound is 41.08 time units before transport. The path length is already 63 pitches. A single path gives a lower bound h on the mean, and integrating the tail above a constant times h gives an upper bound of order h. At fixed positive pitch and speed the transport term eventually dominates. Parallel gates change the space assumptions. This is not a physical speed measurement.

The control builds square layouts explicitly through 16,384 leaves and checks the four-slot pooled races separately.
