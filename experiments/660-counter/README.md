# 660 · Two bits of memory are enough

**At a 10% switch probability,
four states can beat the best
memoryless rule in the long run.
Three cannot.** This holds for
fixed deterministic machines that
remember only past parities.
The best four-state accuracy was
58.4990%, against 58.3333%
without memory. That is about
1.66 extra correct answers per
thousand.

At the same switch rate the
continuous parity pointer of
[655](../655-window/) loses.
The digital reader uses a different
memory update. It can forget
several weak clues at once.

## A working reader

Each new pair supplies d=Y−X.
The machine must answer now.
It then updates a two-bit state
from **only** the parity of d.
The four states can simply count
consecutive even observations,
stopping at three.

    state = 0
    on each current d:
        use high policy if state == 3, low otherwise
        state = min(3, state+1) if d is even else 0

The low policy is sign d, with
zero at zero. Here are two
choices of high policy. The
first gives the best full
answer at an informative state.
The second only adds .75 to d
and compares with ±.5.

| d | −3 | −2 | −1 | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Low | −1 | −1 | −1 | 0 | 1 | 1 | 1 |
| Full high | −1 | −1 | 0 | −1 | 0 | 1 | 1 |
| Shift high | −1 | −1 | 0 | 1 | 1 | 1 | 1 |

At d=0 full high can equally
return +1 as in the project
overview. Both changes have
the same probability under
each law and answers never
feed back into state updates.

The first counter above gives
**58.4848% with full high and
58.4343% with shift high** at 10%.
Both beat the baseline. Three
states cannot beat it even when
allowed every possible decision
on the current d.

### A better four-state rule

The best table at 10% was code
6967. This finding came from
the exhaustive search. Here the
high state is **0**. Start at 3.

| State before reading | Policy | Next if even | Next if odd |
|---:|---|---:|---:|
| 0 | High | 0 | 1 |
| 1 | Low | 2 | 3 |
| 2 | Low | 0 | 3 |
| 3 | Low | 1 | 3 |

From state 3 it takes three
evens to reach 0. Once in 0,
one odd sends the machine to 1.
Only two evens are then needed
to recover. Another odd before
recovery resets it to 3. This
small change lifts accuracy to
58.4990% with full high and
58.4438% with shift high.

The improvement is small and
depends on the switch rate.
At 2% the best four-state
machine instead moves one step
towards state 0 on every even
and one step away on every odd,
saturating at each end. Only
state 0 selects high.

## Proof for finite-state readers

Use [650](../650-evidence/)'s
signed label s chosen uniformly
from −1,0,1 and d=s−q. Start
in equally likely regimes A or
B. Each pair is independent given
the regime. These weights for q
are divided by 40.

    q    −2  −1   0   1   2
    A     1  16   6  16   1
    B     4   4  24   4   4

An even d has probability 3/5
under A and 2/5 under B. After
each pair flip the regime with
probability r=H/100. No labels,
regime, time index or randomness
are inputs to the machine. The
read policy and parity transitions
are fixed. We optimize expected
accuracy averaged over time.

### Recurrent classes suffice

Draw two outgoing arrows from
each state, one per parity. A
closed recurrent class is a group
of mutually reachable states with
no outgoing arrows to other groups.
With positive probability for each
parity from either law, a finite
machine eventually enters one of
these classes almost surely. Indeed
every state has a bounded-length
path to one with probability
bounded away from zero.

Within a closed class, add the
hidden regime to each state.
For 0<r≤1/2 this joint chain is
irreducible. Both choices of
next regime have positive
probability on each arrow.
The finite chain has unique
stationary weights. Time-averaged
expected accuracy converges to
their reward, even when the chain
is periodic. For several classes
the limiting accuracy is a
mixture, so a maximum over
classes is sufficient. Any
smaller class can be embedded
by adding transient states.

### Optimal answers are local

Write the joint stationary
probabilities of state i in
A and B as aᵢ/(2M) and bᵢ/(2M).
Each column sums to 1/2. The
answer is never used in the
transition, so choose the best
answer at each (state,d) without
changing any future probabilities.

As in [658](../658-ceiling/),
switching the answer at each of
d=−1,0,1 gives 10 extra units
under A and costs 20 under B,
each out of 120. At d=0 the
two changes tie with each other.
For |d|≥2 the low answer always
maximizes the fresh weight. Thus
the full reader selects high
exactly when aᵢ>2bᵢ, giving

    G = Σᵢ max(aᵢ−2bᵢ,0),
    accuracy = (140M+30G)/(240M).

The shift-only reader changes
two of those three answers,
so 30G becomes 20G. Its
condition for improvement and
its ranking of memories are
the same.

## Exhaustive results

| States | Labeled tables | Strongly connected | Distinct strong tables up to renaming |
|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 |
| 2 | 16 | 9 | 6 |
| 3 | 729 | 296 | 52 |
| 4 | 65,536 | 20,958 | 892 |

The next table counts labeled
machines where a strict gain is
possible from some initial state
or guaranteed from all initial
states with the best fixed answers.
The last column allows the full
read policy.

| H | States | Some start | All starts | Best accuracy |
|---:|---:|---:|---:|---:|
| 2% | 1 or 2 | 0 | 0 | 58.3333% |
| 2% | 3 | 12 | 12 | 58.6246% |
| 2% | 4 | 2,568 | 2,520 | 59.8304% |
| 10% | 1, 2 or 3 | 0 | 0 | 58.3333% |
| 10% | 4 | 144 | 144 | 58.4990% |
| 50% | Any tested | 0 | 0 | 58.3333% |

At 10% only six four-state
machines up to renaming gave a
gain. The simple run counter was
second. At 2% the three-state
counter for two consecutive evens
gave 58.6163%. A three-state
saturating up/down counter did
slightly better. All three planned
minimum-state predictions held.
At 50% the current regime is
independent of all history, so
even unbounded history cannot help.

## An unknown fixed switch rate

Neither counter needs r as an
input once chosen. Their gains
can be computed at all r∈[0,.5].
For an event in the past, let
its conditional probabilities
given the present A and B form
a column. Appending an even or
odd observation to that event
and advancing through one switch
uses the matrices

    U = [ 3(1−r)   2r     ] / 5
        [ 3r       2(1−r) ]

    V = [ 2(1−r)   3r     ] / 5
        [ 2r       3(1−r) ].

This follows by conditioning on
the preceding regime. The symmetric
stationary transition probabilities
are the same running backwards.

Write a,b for the probabilities
of using high conditional on A,B.
With a fixed high rule the gain
is (a−2b)/8 for full decisions
and (a−2b)/12 for the shift.
There is no maximum with zero
here. A wrong switch costs hits.

For three consecutive evens,
(a,b) is U³ applied to (1,1).
Direct expansion gives

    a−2b=(11−109r+149r²−75r³)/125.

For code 6967, inspect the last
three parities. EEE always
reaches high. OEE reaches high
only if already high before
those three observations. No
other suffix can reach it. Thus
the stationary column z=(a,b)
satisfies

    z = U³ (1,1) + U² V z.

The row sums of U and V are
at most .6, so this is a
contraction. Solving the two
equations gives

    a−2b = (1339−13409r+18193r²−9087r³)
           / (12091+9954r−20533r²+13897r³).

The denominator is positive on
the stated range. Both numerators
decrease strictly by differentiation.
Substitution brackets their zeros
as follows.

| Fixed high rule | Critical r |
|---|---|
| Three consecutive evens | .119164 to .119165 |
| Code 6967 | .117487 to .117488 |

Below the respective zero the
rule helps, above it the rule
hurts. **The winner at 10% loses
its advantage sooner.** If all
we know is r≤.10, both still
give strict gains. With no bound
away from .50, no fixed policy
can guarantee strict gain across
all rates. These are thresholds
for these specific policies.
[658](../658-ceiling/) gives the
information limit 1/6 for parity.

### Startup matters

For the run counter started at
zero there is no gain on the
first three queries. From then
on, the high event has exactly
the stationary run probability.
For code 6967 started at 3,
use z₀=z₁=z₂=0, then apply the
same three-observation recurrence
with zₙ₋₃ on the right to obtain
zₙ. Average the resulting query
accuracies over n=0 through N−1.
At H=10% these give

| Rule | First 128 | First 512 | Long run |
|---|---:|---:|---:|
| Three evens, full | 58.4813% | 58.4839% | 58.4848% |
| 6967, full | 58.4948% | 58.4980% | 58.4990% |
| 6967, shift | 58.4410% | 58.4431% | 58.4438% |

These are exact recurrence
calculations rounded for display.
The formula for 6967 follows
from its transitions after the
search. Its advantage has not
been tested against other
families of noise laws.

## Attempts to break the lower bound

**A single favorable query.**
Use two states, initially high.
The first odd reading moves the
machine to an absorbing low state.
After three observations it
selects high precisely on EEE,
matching the good fourth query
of the larger counter. Eventually
it always uses low. This is why
the result concerns sustainable
time averages.

**More informative updates.**
Allow the memory transition to
inspect the full old d. At 10%,
two consecutive |d|=2 observations
give odds above two by 658. Three
states tracking this run suffice.
At 2% one such observation works
and two states suffice. Thus the
parity restriction matters. A
clock supplied to the decision
or update would also change the
class of machines.

**Sensor access.** By
[659](../659-enclosure/) the
654 waves allow both D and W
to be rounded individually to
the correct d at either tested
width, even with additional
errors of ±.01 in each. Every
total error is below .053, well
inside half a unit. One external
implementation can use rounded
D for the answer and parity of
rounded W for the next state.
For the shift version it could
even apply the bias directly to D,
since the smallest ideal threshold
margin is .25.

The previous pointer's population
accuracy after 128 observations
at 10% and h=1/64 is at most
58.179% under 655's first wave
budget. Here we supply a digital
counter, a fixed transition table
and output logic. The two bits
count only persistent state. We
still require preparation, a
fresh receiver per query, sensors,
timing, control logic and a
reliable reset at startup. No
circuit cost or autonomous parity
operation has been established.

## Reproduction

Run `python3 counter.py` then
`python3 check.py --details` with
standard Python. The [plan](PLAN.md)
specifies the table encoding.
The driver computes reachability
using bit sets and picks the
smallest transition code under
every permutation of state names.
It solves the joint stationary
equations by integer elimination
and rational back substitution.

The checker enumerates every
labeled graph again, finding
the inclusion-minimal reachable
sets by traversals from each
state. These are exactly the
closed recurrent classes. For
each possible root in a class
assign new numbers in order of
first discovery while scanning
the ordered edges. This gives
the smallest code for that root
since assigning a larger unused
number at the first difference
can only increase the code.

The checker reconstructs all
(s,q) probabilities, verifies
the positive primitive stationary
vector by one exact update, and
maximizes over the three answers
or both shifts directly. All
2,853 [stationary certificates](tests.csv)
and 12 [exhaustive summaries](controls.csv)
passed with exact arithmetic.

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-660)
