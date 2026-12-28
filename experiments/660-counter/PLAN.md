# 660 · How many states beat a losing parity pointer?

After 655, 658 and 659 the project proposed a digital
comparison. The pointer loses
at a 10% switching hazard, yet
three consecutive even differences
give useful evidence. What is
the minimum deterministic memory
for a sustainable improvement?

## Contract

Use laws A and B from 650,
equiprobable initially, flipping
independently with probability
H percent after each query.
Observe the current d=s−q.
The state before this pair and
d may determine **any** answer.
The next state must depend only
on the old state and whether d
is even or odd. Fix all maps in
advance. No step number, outside
clock state, label, regime or
extra observation enters them.
Any independent initial state is
allowed. Score long-run expected
accuracy averaged over time,
including periodic machines.

Test H=2,10,50 and k=1,2,3,4
states. Enumerate every labeled
transition table, k^(2k) in all.
Use the positive transition
probabilities to split into closed
recurrent classes. For each class
solve its exact stationary joint
distribution with the hidden law.
Find the optimal state-dependent
answer on each current difference,
also the best additive choice
between 0 and .75 before ordinary
cuts ±.5. Use low action at ties.
Report what changes under a rule
that must work without knowing H.

## Predictions before enumeration

* At 10% predict no strict gain
  over 7/12 through three states.
  Expect four to suffice via the
  saturating length of the current
  run of evens. Check whether that
  simple counter is optimal at four.
* At 2% predict a two-even run
  will suffice and two states
  still fail. At 50% predict
  failure for every state count,
  consistent with 658.
* Check the three-even rule at
  unknown fixed rates and its cost
  over 128 and 512 decisions.
  Try to break any apparent lower
  bound by looking at a transient
  decision and by permitting full
  past differences for updates.
* Translate 659's certificates
  to the parity and current inputs
  under ±.01 additional error, but
  charge an external clocked digital
  reader. This experiment does not
  derive a finite-state circuit
  from the receiver equation.

## Tables

Write tests.csv in increasing
k,H,code order for each strongly
connected machine up to relabeling.

    k H code copies mass A0 B0 A1 B1 A2 B2 A3 B3
    mask correct shift

Code is the base k integer with
digits in order even then odd from
state 0, even then odd from state
1, and so on, most significant
first. Include leading zeros.
Choose the smallest code across
state permutations. Use zero at
k=1. Copies counts distinct labeled
tables in the class.

Save the unique relatively prime
integer vector Ai,Bi giving joint
weights for state i and law A,B.
Pad unused states with zeros.
Each law's weights sum to mass.
Mask bit i marks Ai>2Bi.
Correct and shift are the best
accuracies under the two answer
classes times 240 mass.

In controls.csv write 12 rows
in k,H order over all labeled
machines, including reducible ones.

    k H total strong orbits possible guaranteed
    bestK bestCode num den

Strong counts strongly connected
tables and orbits counts these
up to relabeling. Possible counts
tables with some closed class
beating 7/12, guaranteed those
with all closed classes beating it,
using the respective optimal fixed
answers. Give the best unrestricted
accuracy as a reduced fraction.
Among maximizing recurrent classes
pick smallest size then smallest
code as witness.

Use exact integer and rational
arithmetic with no tolerances.
Independently enumerate graphs,
verify canonical representatives,
stationary weights, all fresh
label counts, extrema and every
entry. Report failed predictions.
