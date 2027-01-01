# One reading point for two operations

Experimental · 1 January 2027 · [Chain](collision.py) · [Same reader](one_site.py) · [Reuse](cascade.py) · [Many crossings](TRAINS.md)

**At tick 8 read the position of site zero.** Put the two inputs at sites −8 and 8 for addition, or at −7 and 5 for multiplication. A one is a small traveling bump. A zero omits it. Neither sender needs the other bit. There are no commands after launch.

| A | B | First launch | Second launch |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 |
| 0 | 1 | 1 | 0 |
| 1 | 0 | 1 | 0 |
| 1 | 1 | 2 | 1 |

Changing the launch coordinates selects the operation. The timing, input shape and background spacing are deliberate. This gives two bit operations in a prepared integer chain. No efficiency or physical realization is claimed.

## What makes a pulse wait?

Keep the [same reciprocal interaction](bounded.py) at scale 24, cap 20. Each update adds the impulses on a site to its velocity and then adds velocity to position. Put the sites initially at 45 times their index. Write u for the displacement from this background. In the two starting snapshots, put a unit displacement at r−1 then r for a pulse moving right, or at l+1 then l for one moving left. These are its previous and current positions in the chain. Start far enough from either free end that its motion cannot reach the readout. Information travels at most one link per tick.

The force at successive separations 43 through 47 is 13, 13, 14, 15, 15. The common part cancels between two neighbors. For displacement jumps of at most one, the update reduces to

    u[i,t+1] = u[i−1,t] + u[i+1,t] − u[i,t−1].

Thus an isolated pulse translates one site each tick. Two approaching pulses crossing **between** sites also obey the same linear equation. They never make a jump of magnitude two. If they land together **on** site j, the displacement there is two. In the preceding row the two neighboring sites each held one. At the double height, the two restoring impulses are each one unit smaller than the linear prediction. The next row is therefore the same double at j. At the following tick the two units reappear at j−1 and j+1. Both have lost one tick.

For any T ≥ 5 the launch (−T,T) gives A+B at the origin at time T. With (−T+1,T−3), a pair meets at −1 at time T−2. After the hold its right-going unit reaches zero at T. Either lone pulse has already passed. The value is AB. The two-bit truth table follows directly. In a single centered launch the sum is visible at the meeting and the product two ticks later one site to the right.

## What if a pulse has to do more work?

Launch a right mover at −s if the first bit is one. The i-th additional bit, for i=1 through m, sends a left mover from

    s + 2 jᵢ + i − 1,    jᵢ = 5i.

For all ones the i-th meeting is at jᵢ and tick s+jᵢ+i−1. Each previous delay puts the traveler in exactly the right place. Read jₘ+2 at time s+jₘ+m+2. A missing partner means at most m−1 delays, so the traveler has already passed. If the first bit is absent there is no right mover. Every left mover has gone past the reading point. The [train proof](TRAINS.md) guarantees that each partner can delay the traveler at most once. The result is the product of all m+1 bits. No intermediate observation or steering is used. The early pulses for false products remain in the system. This is a scheduled chain of conjunctions, with no general rule for connecting arbitrary gates.

## Controls

* The two spacings giving exactly this five-impulse pattern up to a constant are 45 and 48 among positive integer spacings at these settings. The checker scans through 480. Beyond the cap the required unit slopes are impossible. At spacing 62 the pulses pass through without waiting. The [rounded slope 1/5](PRODUCT.md) that worked for the driven bit gate also loses this effect.
* Moving a launch by one site can turn a meeting into a crossing between sites. No change in pulse count is needed.
* The proofs concern the interior. In a finite free chain the background tension moves the ends. For the single reading it suffices to put them beyond distance T from the origin. In the multi-stage test they are farther than the reading time from the target.

The independent position and velocity programs check two spacings, changes of phase, 128 trials with the same reader, every bit string of lengths two through eight and selected longer cases up to 24 bits. They use only integer dynamics. The extra cost of the long chain is in space, synchronized launch and waiting time.
