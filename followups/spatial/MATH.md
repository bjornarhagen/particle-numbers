# Equations, guarantees and limits

This note accompanies [README.md](README.md). These are deductions for an engineered spatial receiver. No timing or energy advantage for physical hardware follows from the proofs.

## 1. Information at the boundary

The input is the same sampled circle-valued field as in the [earlier model](../loops/MATH.md). Let the grid side N satisfy 3≤N≤256. Put the phase in turns, with integers identified. A lift on the plane changes by a on going one period to the right and b on going one period up. Assume |a|,|b|≤32 and that true phase changes on every forward grid edge are strictly smaller than half a turn in magnitude. Errors are permitted when they preserve this lift. For example, if each direction has error ≤η turns and the absolute directional derivative is bounded by L, it suffices that L/N+2η<1/2 in that direction.

Read one horizontal row and one vertical column at the same fixed origin, including each closing edge. This is 2N−1 arrows and 2N comparisons. For adjacent fractional phases u,v in [0,1), set

    c = −nearest_integer(v−u)
    f = v−u+c.

Here c is the signed crossing of the phase cut, in {−1,0,1}. The shortest angular step is f. Reject a half-turn tie. Under the promise f is the increment of a consistent lift. Summing f around each track gives the axis degree. The raw differences sum to zero, so c has the same sum. In particular an arbitrary *constant* change of reference angle on either track changes individual cuts but preserves its total. The alternative f is measured directly by the relative angle of adjacent complex arrows. Neither launch needs the winding labels. Sensor errors already introducing additional unseen turns are outside this guarantee.

For each track, take one directional chain through the N edges. Let M be the number of output sites. Nominally M=65. Each edge gets a fixed rotation factor Rᵢ=exp(2πi cᵢ/M), or use fᵢ in place of cᵢ. In the signed-cut version there are only three choices, corresponding to one step forward, one backward, or no step. Write P₀=1 and specify the stationary local targets

    Pᵢ ← Rᵢ Pᵢ₋₁       i=1,…,N.

By multiplication the last value is exp(2πi a/M) on one track and exp(2πi b/M) on the other. This bounded angle contains a recoverable signed input on the specified box. In particular this implementation does not avoid the information needed to reconstruct the labels. Every partial product stays on the circle even for an arbitrarily folded input track.

## 2. Writing a spatial wave

Make two parallel chains of M sites attached to the last input sites. At site zero each begins with X₀=1. Carry the final transfer down a line of local copies J and build the carrier by a single multiplication per site.

    J₀=P_N
    Jⱼ ← Jⱼ₋₁
    Xⱼ ← Jⱼ Xⱼ₋₁       j=1,…,M−1.

At equilibrium the tracks therefore contain exp(2πi a j/M) and exp(2πi b j/M). Only the final local comparisons and the winding readout close the seam. The directed generation paths start at a mark. This is a field on a wired array with a distinguished origin, not a homogeneous law on an unmarked torus.

At site j let u,v be the two signed carrier phases, centered in [−1/2,1/2]. Let p,q be the centered angles from the respective preceding sites to the current sites. These can be read as the arguments in turns of Xⱼ conjugate(Xⱼ₋₁). At zero use predecessor M−1. Define the local test

    pass if M |p v − q u| < θ,     θ=1/2.

On failure set Wⱼ=−1. On passing choose the arrow from the channel with larger |step|, breaking ties in favor of the first. Reverse its phase by complex conjugation if its step is negative. W is an actual complex wave, with each arrow of unit length at equilibrium. The dynamical versions have separate driven W cells. An implemented detector uses the same local arithmetic even at a zero-length transient, with argument of zero set to zero and normalization bounded. No conclusion is drawn from an early winding.

### Proof

Let A=(a,b), L=max(|a|,|b|) and t=j/M. With M>2L the neighboring steps are exactly p=a/M, q=b/M, including across the seam. At a site write (u,v)=tA−(k,l) for the nearest integer pair. An odd M removes half-turn ties at all nominal sites. The test quantity equals |bk−al|, an integer. Therefore every 0<θ≤1 makes exactly the same selections in exact arithmetic. No selection requires a divisor search.

For A≠0 that integer vanishes precisely when (k,l)=sA for a simultaneous whole-turn position s. The centered phases then imply |t−s|≤1/(2L). Conversely within this distance both nearest integers are those of that return, ignoring a possible tie at an endpoint. The selected channel, after the optional reversal, is exp(2πi L(t−s)). It runs from −1 through +1 back to −1 on that interval. All positions outside the intervals are held at −1.

To count the intervals in the proof only, let d=gcd(|a|,|b|). Write A=d(h,k) with relatively prime coordinates. Both coordinates of sA are integers exactly when ds is an integer, by an integer linear combination of h and k giving one. Thus there are d return positions per unit period. Intervals have width 1/L≤1/d, so their interiors are disjoint. Each contributes exactly one positive turn. Endpoint ties have the same value −1 from either side. Either channel is correct for equal speeds. A single nonzero input gives adjacent intervals that touch. With A=0 every output equals +1 and the winding is zero, our convention for gcd(0,0).

The ideal continuous pattern has a nondecreasing lifted phase of slope L on those intervals and zero elsewhere. Every adjacent phase change, including the closing edge, lies between 0 and L/M. Since this is below half a turn, shortest chords preserve the exact count. This is why a narrow return does not need to land on a sampled site. The geometry of the intended waveform is proved before choosing a representation for the final winding measurement.

### What can be simplified?

The determinant rejects nearby paths that run past a return without going through it. At θ just above one, (31,32) gives three turns instead of one. With no comparator the fast channel always passes and its winding is L. A fixed rule of the form “pass when max(|u|,|v|)<r” cannot work for every pair on M=65 with the same output choices. For (32,32) the neighbor of site zero has both absolute phases 32/65. Rejecting it connects +1 to −1 and makes the winding undefined. A larger radius accepts every site of every pair. The near miss (31,32) would then give 32.

The marked phase reference has a specific job. Shifting both profiles by the same spatial displacement moves the return windows together and preserves winding. Turning both arrows by the same angle generally does something different. Arbitrary static track offsets can be removed by copying each initial unit anchor along its own chain as an extra pilot C and using Xⱼ conjugate(Cⱼ) at each site. Both the carrier and its own pilot must see the same anchor. This costs two more lines of M−1 phasors. The pilot experiment in [audit.py](audit.py) checks their equilibria. Even this variant still uses the same spatial indexing and alignment of the two tracks. No continuously rotating reference is required.

## 3. Two clock-independent realizations

### Continuous relaxation

Each arrow or copy cell z obeys the autonomous equation

    dz/dt = κ (target − z).

The targets are the local rules above. Each rate κ may differ. Assume 1≤κ≤2 in the numerical tests and use only the lower bound in the proof. Drives are held constant. A disk-bounded initial state remains disk-bounded, because each solution is a convex mixture of its initial point and past disk-bounded targets. Every upstream path is acyclic. The detector can switch during settling but cannot affect upstream motion. No phase oscillator, synchronized numerical tick or explicit time variable occurs in these equations.

Let Qᵣ(t) be exp(−t) times the sum of tⁱ/i! for i from 0 through r−1. After r unit-rate copy stages the maximum error from arbitrary unit-disk initial states is bounded by 2Qᵣ(t). Indeed Q₁=e⁻ᵗ, Qᵣ′=Qᵣ₋₁−Qᵣ and Qᵣ(0)=1. The same comparison holds for faster cells since the envelope decreases and the previous envelope is smaller. In a product of two disk-bounded factors the error is at most the sum of their errors. At each such junction add the numbers of error paths and use the larger depth plus one. This proves the bound 2 times path count times Q of the maximum depth by induction.

A prefix has depth at most N. At carrier j, the longest path has depth N+j+1 and there are at most j+1 error paths. The last J and the last preceding X both enter. At worst depth 321, including a pilot if present as an extra parallel path of smaller depth, the combined normalized-phase input before taking its argument has error below

    132 Q₃₂₁(416) ≤ 132 exp(−416) 416³²⁰ / [320! (1−320/416)] < 0.000076.

The last inequality bounds the earlier terms by a geometric series. The pilot is not needed for fixed identity anchors. With a minimum rate ρ instead of 1, replace time by ρt throughout.

A complex error e<1 from a nominal unit phasor perturbs its angle by at most ε=arcsin(e)/(2π) turns. If ε<1/(6M), each phase and signed step stays on the intended branch. The steps change by at most 2ε. The determinant changes by at most 3ε before multiplication by M, using that all centered angles have magnitude at most 1/2. The test therefore stays on the right side of θ=1/2. Unequal speed magnitudes are separated by at least 1/M and cannot exchange order. In a tie, either choice has the same nominal oriented arrow. When both inputs are zero, either sign remains close to +1. Hence the detector target is within 2 sin(πε) of its nominal value. After eight more units the final W error is below 2 sin(πε)+2 exp(−8)<0.000746. The ideal polygon's distance to zero is at least 0.02416. Consequently all t≥424 suffice, even from arbitrary initial states in the disk.

This is a sufficient bound. It does not say that transient outputs are reliable before then. Without a lower rate bound, arbitrarily slow links rule out any finite deadline of this kind. A broken link need not converge at all. Euler steps in the software simulate these continuous equations and are not required by the mathematical device.

### Finite asynchronous overwrite

Use one of 65 equally spaced phase codes, numbered 0 through 64. A signed cut adds its signed one-step rotation modulo 65. Products of arrows add their phase codes. Differences are centered at −32…32. With centered phase codes U,V and step codes P,Q, the test is

    2 |P V − Q U| < 65.

Keep the oriented faster code or emit code 65 for the extra output value −1. Seven bits suffice per stored site. Wider intermediate arithmetic is needed. Each product has magnitude ≤1,024, the difference ≤2,048 and its doubled absolute value ≤4,096. This is a finite implementation of the local spatial law. It uses modular phase arithmetic and two local products. It is not a continuous wave equation.

A site overwrites itself from its predecessors on any update. With fixed fresh input, every site at depth r is permanently correct after r fair rounds. One fair round means all cells have had at least one opportunity to update from current predecessors. This is a proof device, not a synchronized instruction. The bound is N+66 including the detector. A random order, reverse order and a forward dependency order were run. The proof permits independent individual firing orders. Mere eventual fairness provides no wall-time bound. The test for a valid reading remains an external waiting convention unless completion signalling is added.

The update allows overwriting old results. Dissipation or equivalent state loss matters for this guarantee. For example on a compact finite-volume state space a volume-preserving closed flow cannot settle to the correct winding from almost every starting state if the wrong-winding region has positive volume. At each time the preimage of that region would have the same positive volume, whereas eventual correctness almost everywhere would force those volumes to tend to zero. This argument leaves open prepared special states, open systems and transient reads.

## 4. Sharp limits and costs of the replacement

* **Sample count.** A polygon of M nonzero samples whose straight edges avoid zero has each signed increment strictly smaller than half a turn. Its winding has magnitude below M/2. Thus 65 is necessary and sufficient for this readout through 32. It is not a universal storage lower bound for other wave representations.
* **Final sensor.** Maximum angular step L/M gives minimum chord radius cos(πL/M) for unit arrows. Independent complex errors smaller than this cannot alter winding. Independent angular errors must be strictly below (1/2−L/M)/2 for the worst case. For 32 on 65 sites this is 1/260 turn per site. Two equal, opposite errors at that boundary can make one edge exactly antipodal. Complex clearance is also tight by moving both endpoints of a maximum edge by its chord midpoint vector toward zero.
* **Static gain.** Suppose every signed input rotation has the same multiplicative gain g. Effective sample positions are gj/M. Away from the seam, M times the absolute determinant is g times a nonnegative integer, so θ=1/2 still works if g>1/2 and gB/M<1/2 for B=32. At site zero both phases are zero, so the seam step does not affect its value. To close the last spatial gap without ambiguity require |1−g(M−1)/M| B<1/2. These inequalities suffice even for a small backward closing arc. At M=65 they give 4095/4096<g<65/64. The low endpoint produces an antipodal closing edge for (32,32). The high endpoint makes a carrier step ambiguous. Outside the interval some cases can still succeed by aliasing. This is a local guarantee around gain one, not a bidirectional classification of all gains.
* **Transfer information.** If the two tracks are separately summarized for unknown partners, a zero on the other track forces 33 distinguishable magnitudes on each track, at least six fixed bits. Our seven-bit phase codes preserve sign too. This lower bound is about that interface, not about the number of receiver sites.

The longer-wire alternative in [receiver.py](receiver.py) pads each input to 256 cuts with identity factors. Eight levels of pairwise products yield each transfer. Six levels of binary copies give 64 replicas. Six further levels combine prefixes at spacings 1,2,4,8,16,32. Add one detector level. The resulting 21 dependency levels trade local paths for a tree with nonlocal wiring and 2(255+126+384)+65=1,595 stored cells. The program verifies the level evaluations, not physical routing or wire delay. The continuous timing proof above is for the serial network only.
