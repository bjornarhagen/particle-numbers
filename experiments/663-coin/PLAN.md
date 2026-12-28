# 663 · Can a random update buy a smaller memory?

An exploratory project note proposed
a one-bit exception to the deterministic
bound in [662](../662-cutoff/).
Check the proposed counts before
extending them. The proposed input
law, bit rule and three reported
accuracies are exploratory evidence.
The global comparison grew out of
the project's question and an
algebraic derivation during planning.

## Experiment

Keep the [660](../660-counter/)
task and time-averaged objective.
The hidden law begins equally A or B
and flips after each query with
probability r∈[0,.5]. Labels are
uniform on −1,0,1. Noise q has
integer weights divided by 40.

    q   −2 −1  0  1  2
    A    1 16  6 16  1
    B    4  4 24  4  4

Begin with a false bit. Observe
the current d=s−q and predict
**before** updating the bit.
False uses sign d. True uses
sign d for |d|≥2, unchanged for
|d|=1, and +1 at d=0. Odd d
clears. Even d sets true with
probability p, otherwise leaves
the bit unchanged. Each random
choice is independent of the
stream and past. For p=1/32
try to reproduce

| r | Long-run accuracy |
|---|---|
| 0 | 46001/78792 |
| .02 | 24913/42696 |
| .10 | 68951/118392 |

At .02 expect odds 233/113 for
A over B given a true bit.
Seek an exact range of useful
p, the optimum, startup effects
and failures under changed rates.

## Predictions from algebra before enumeration

With a,b the conditional true-bit
probabilities under the current law
A,B, expect gain (a−2b)/8 over
7/12 in this family and

    a−2b = p[1−27r−6(1−2r)p]
            /[6+13r+(13−r)p+6(1−2r)p²].

Predict that the best positive gain
over **all** homogeneous randomized
two-state parity updates is attained
inside this family, and is possible
iff r<1/27. Try to disprove this
on an exact full grid of transition
probabilities and check the general
proof including r=0,.5, reducible
and periodic chains. Compare gains
with the same output restrictions
and deterministic memory, including
always using the low policy.
Discuss the difference between
fresh randomness, a randomly
chosen fixed machine and a stored
pseudorandom generator state.

## Tables

Use r in order 0,1/50,3/100,
13/426,7/200,1/27,1/10,1/2.
Use p in order 0,1/256,1/64,
1/32,1/16,1/8,1/2,1.

Write tests.csv with 64 rows
in r then p order and columns

    rn rd pn pd an ad bn bd num den first128 first512

Save r,p,a,b and long-run accuracy
as reduced numerator-denominator
pairs. First128 and first512 are
mean expected accuracies over that
many queries from false rounded
down in units of 10⁻¹². Check the
first-query indexing explicitly.

Write controls.csv with eight rows
in r order and columns

    rn rd cutoff optimum accuracy total above
    x y z w num den

Cutoff is the upper endpoint of
the open interval of p giving
strict gain, optimum the maximizing
p and accuracy its long-run score,
all rounded down in units 10⁻¹².
Use p=0 and cutoff=0 if no gain.
For the finite challenge use

    x,y,z,w ∈ {0,1/64,1/32,1/16,1/8,1/2,1}

independently, false-to-true
chances on even and odd then
true-to-false on even and odd.
Total is 2401 tuples, above counts
those strictly beating 7/12 with
their best output. Save the first
lexicographic attaining the grid
maximum, encoding values as
probabilities times 64. Num,den
give this grid accuracy as a
reduced fraction.

Use exact integers and rationals.
Test algebraic optima by strict
polynomial signs or interval
bounds. Independently reconstruct
the transition process and rewards
from the laws. Require agreement
on every integer without tolerance.
Record failed predictions and do
not discard unfavorable trials.
