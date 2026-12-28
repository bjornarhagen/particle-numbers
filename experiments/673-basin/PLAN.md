# 673 · Is counting consecutive evens enough at any size?

After the randomized cutoff in
[666](../666-flux/), the project
asked for a proof and checks of
the proposed deterministic extension
of [662](../662-cutoff/). The
conjecture, argument and constants
below precede the new trials.

## Claim

Use [660](../660-counter/)'s task,
timing and long-run expected reward.
Fixed deterministic updates read
only old memory and parity. Outputs
read old memory and full d. No
clock, labels, external storage or
state initially correlated with
the source. The law flips with
fixed probability r in [0,.5].

Predict that some machine with
at most k states, k≥3, beats 7/12
exactly when counting k−1 consecutive
evens does. Use 662 for the small
sizes. For k≥4 define

    g(z) = (3(1−r)z+2r)/(3rz+2(1−r)).

The cutoff should be the unique
r giving g applied k−1 times
to 1 equal to two. Also predict
that at the cutoff the only
recurrent graph attaining odds
two is the saturating run counter
up to state names.

Try to break the proof by following
all-even predecessors of a state
with maximum odds. Check the
terminal set carefully. Its even
preimage may exclude the starting
state. If just one state lies
outside, expect a bound on total
variation from the second moment
of the posterior mean to close
the gap. Check all key numerical
inequalities exactly on the range
.119≤r≤1/6 including variation
below .24 and contraction below
.61. Confirm the cutoff exceeds
.119 for k≥4. Treat limiting,
periodic and reducible cases.

## Challenge graphs

For k=4,5,6,8,12,16, use states
0 through k−1. Define the even
and odd successors E,O.

0. Saturating run. E increments
   to a maximum k−1. O resets to 0.
1. As 0 but E cycles modulo k.
2. As 0 but E fixes k−2 too
   and O takes k−2 to k−1.
3. As 0 but O takes 0 to k−1.
4. As 0 but E fixes k−3 too
   and O takes k−3 to k−2.
5. E fixes all states. O cycles
   modulo k.

For graphs 6 through 15 use
random.Random(673000+100k+graph).
At each state in increasing order
draw randrange(2), then randrange(k).
If the first draw is zero use
the next state modulo k for E
and draw two for O. Otherwise
swap them. The cycle guarantees
strong connectivity. Check every
graph. No selection by score.

## Tables and checks

Write controls.csv for k=4 through
16 then 24,32,48,64 with columns

    k lower upper

Use cutoff times 10²⁴ rounded
down and that integer plus one.
Require the two odds comparisons
to bracket two, allowing equality
at the lower endpoint.

Write tests.csv with 480 rows
ordered by k,graph,arm and columns

    k graph arm rn rd peak depth size omitted num den tvn tvd

Use arms 0 through 4 in order
.119, the cutoff rounded down
in units 10⁻¹², one such unit
higher, 1/6 and 1/4. Record
the reduced switch probability,
smallest index at maximum odds,
depth and size of its terminal
set under taking even predecessors,
and whether that final preimage
excludes the peak (1 for yes).
Depth counts strict enlargements.
Record maximum odds and total
variation between the two memory
distributions conditioned on law
as reduced pairs.

Solve for stationary weights using
exact arithmetic. Independently
check every recorded integer,
with zero tolerance. Reconstruct
memory and law transitions directly
from s,q. Check the predecessor
sets, proper terminal cases and
all inequality constants. Retain
any counterexamples. The graph
tests are finite challenges only.
The universal conclusion requires
the mathematical argument.
