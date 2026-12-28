# 656 · Recover a law that is absent from the reader

The project suggested inverting
the noise convolution after
[650](../650-evidence/). Can an
external statistical reader trained
without labels beat fixed templates
on new laws? Use exact arithmetic.
There is no wave simulation here.

## Contract and readers

Each pair gives d=Y−X=s−q, where
s is uniform on −1,0,1 and q is
independent with unknown masses
on −2 through 2. The pairs are
independent given the law. The
reader sees n old d values and a
new d. Only the scorer sees any
labels. A common independently
chosen Y carries no evidence.

Use integer masses divided by 40.
A and B come from 650. C and D
are a new reversed pair, reserved
for transfer. They have identical
absolute d laws. Their signed d
laws differ only at −3 and +3.

    q   −2  −1   0   1   2
    A    1  16   6  16   1
    B    4   4  24   4   4
    C    1  15   8   4  12
    D   12   4   8  15   1

Keep all following rules fixed
before computing scores. For
known q masses p, assign each
candidate label s the weight
p(s−d), zero outside support.
At ties prefer sign(d) including
zero, then the smaller s.

* Blind returns sign d.
* Oracle uses the true current
  law. This is an upper bound.
* Template uses the two known
  A/B laws with equal prior odds,
  updated on all old d values.
  Use even on C,D where its
  assumption is false.
* Informed uses the correct
  two-law family (A/B or C/D)
  with equal prior, also updated
  on all old d. This comparison
  knows both candidate laws.
* Learn uses only the support and
  uniform independent s. Estimate
  uᵢ=Pr(d=i) from history. Set

      p̂(±2)=3u∓₃
      p̂(±1)=3(u∓₂−u∓₃)
      p̂(0)=1−3(u₂+u₋₂).

  Clip negative masses to zero
  then normalize. At n=0 return
  sign d. Record how often any
  unclipped mass was negative and
  its raw L1 estimation error.

## Predictions

Prove identifiability under the
contract and seek counterexamples
if label frequencies or independence
are unknown. Give a finite-sample
bound. Expect consistency, but a
loss against the informed template
on average at short lengths.
Predict improvement over blind
and the A/B template at n=48 on
the equal C/D mixture. Try to break
the improvement under a hidden
switch to the reversed law. Expect
swapping C,D to cost accuracy
versus both persistence and blind
for Learn at n=48. Report any
failures or ties, the source of
information, resolution and costs.

## Tables and checks

Use n=0,1,2,4,8,16,32,48, and law
codes A=0, B=1, C=2, D=3. For
each fixed old law train on its
exact history distribution, then
score every possible query under
either that law (tests.csv) or its
partner (controls.csv). The switch
is unannounced. Keep the decoder
unchanged. Each file has 32 rows
in n,old order and columns

    n old current mass blind oracle template informed learn negative l1

Use integer mass=120ⁿ. Record
each accuracy times 120 mass.
Negative is the probability that
any raw estimate is below zero
times mass. L1 is mean absolute
error summed over q of the raw
estimate of the old law times
40 n mass. Use zero for both
estimator diagnostics when n=0.

Compute exact expectations by
grouping sufficient counts, with
no random trials. The learner
needs four tail bins plus their
complement. A/B needs four absolute
value bins and C/D just three
bins distinguishing the extremes
from everything else. Independently
replay with alternative history
counting and fresh-case scoring.
Include a brute-force small n
check. Require exact agreement
on every cell.
