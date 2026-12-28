# 658 · A switch rate beyond which no history helps

**If the law flips with probability
between 3/13 and 1/2 per step,
including both ends, no amount
of unlabeled history improves the
best memoryless decision here.**
For a reader retaining only the
parity of earlier differences the
cutoff is 1/6 on this same model
with H≤1/2. Below each cutoff
some finite history helps, but the
possible gain can be very small.

At a 23% switch rate, six earlier
observations are enough for a strict
gain using full evidence. Even an
unlimited history can add at most
**0.33 correct answers per million**
in expectation. An experiment with
an ordinary number of trials could
easily miss such an improvement.

## What is hidden?

Use exactly A and B from
[650](../650-evidence/). Start with
equal chances. After every pair
independently flip the law with
known probability H between 0 and
1/2. Only the observations carry
clues about the law. The reader
never gets the realized switch
times, correct past answers, or
future observations. The fresh
pair supplies its full difference
d=Y−X. History supplies either
every past d or just whether each
one was even.

The upper restriction on H matters.
At H=1 the law alternates every
step. Earlier evidence from even
lags then comes from the current
law and can help again.

This includes the information in
the exact pairs because Y is drawn
independently. A wave evolving from
those pairs, a fixed initial state
and independent auxiliary randomness
can be simulated by a reader given
the pairs. Therefore even unlimited
wave precision cannot beat the
full-history bound under these
conditions. A hidden phase tied to
the regime, information about q
separate from the pair, feedback
from previous correct answers or
a visible change signal would give
the reader additional information.
The parity-only result requires
that the past retain **only** parity.
For example, a physical write that
is merely near ±1 may carry small
additional signals.

## Proof of the cutoff

Let z be the odds of A before
the next pair. The best action
at every d uses policy B of 650
unless z>2. Only at d=−1,0,1
can changing the action improve
accuracy. Each such change earns
10 units under A but loses 20
under B. Consequently the optimal
gain above 7/12 after n earlier
observations equals

    Σ over histories w of max(a(w)−2b(w), 0)/8,

where a(w) and b(w) are history
probabilities conditional on the
**current** regime A or B. This
uses equal prior regime probabilities.
The odds for w are a(w)/b(w).

After an observation with likelihood
ratio L, multiply z by L. Mixing
the two masses with the switch
probability gives next odds

    F_L(z) = [H+(1−H)Lz]/[1−H+HLz].

This is nondecreasing in both z
and L for H≤1/2. Thus the largest
possible prior after n observations
is Fⁿ(1), using F=F_L at the
largest available L every time.

| Past evidence | Strongest observation | Probability in A | Probability in B | L | Next best ratio K |
| --- | --- | ---: | ---: | ---: | ---: |
| Full | d=±2 | 34/120 | 16/120 | 17/8 | 19/16 |
| Parity | Even | 72/120 | 48/120 | 3/2 | 2/3 |

Every such sequence has positive
probability. Hence **strict gain
is possible iff Fⁿ(1)>2**. A single
past pair suffices when

    L−2 > 3H(L−1).

This requires H<1/27 for full
evidence. For parity it is impossible
with only one past parity bit.

If F(2)≤2, monotonicity keeps all
future odds at most two, including
equality at the boundary. Conversely
if F(2)>2, then F(z)−z is strictly
positive throughout [1,2]. Indeed,
its numerator is concave and positive
at both endpoints. It has a positive
minimum there, so the iterates cross
two in finitely many steps. Solving
the strict inequality gives

    H < 2(L−1) / [3(2L−1)].

This proves the cutoffs. It also
covers an infinite stationary past.
The inequalities a≤2b at and above
the cutoff hold on every finite
history event and hence on their
generated sigma algebra by monotone
extension. Equivalently, a decision
based on infinitely many observations
can be approximated in probability
by finite-history decisions.

## How rare is a useful history?

For the past j observations let
aⱼ,bⱼ be the probabilities, given
the current regime A,B respectively,
that all j are strongest. Start at
a₀=b₀=1. For strongest-symbol
probabilities p in A and q in B,
symmetry of the stationary regime
transition gives

    aⱼ₊₁=(1−H)p aⱼ + Hq bⱼ
    bⱼ₊₁=Hp aⱼ + (1−H)q bⱼ.

Use policy A only on this event.
It earns (aⱼ−2bⱼ)/8 above baseline,
an achievable gain for any history
length at least j. We test j=n
and n+1, with n the first length
allowing an advantage.

For H>0 the prior odds after a
switch opportunity never exceed
(1−H)/H. Iterating F from that
upper value moves down and stays
above the positive fixed point.
Use U after 128 such iterations.
This bounds the odds from any
length of past starting at one.

If anything other than a strongest
observation occurs, odds immediately
after its transition are at most
F_K(U). Let r be the fewest further
strongest observations needed to
get strictly above two from there.
No history can help without at least
r consecutive strongest observations
at its end. For histories consisting
only of strongest observations this
also holds because r≤n. Indeed
F_K(U)>1 below the cutoff, as
KU>1 for both choices of K.
In the gain sum use b(w)≥a(w)/U
on this necessary event. Thus

    optimal gain ≤ aᵣ(1−2/U)/8.

At H=0 use the regime oracle's
gain 1/8 as an upper bound.

| H | First n, full | First n, parity | Optimal gain with 8 full | Optimal gain with 8 parity |
| --- | ---: | ---: | ---: | ---: |
| 0 | 1 | 2 | .042778 | .030843 |
| .02 | 1 | 2 | .029766 | .020295 |
| 1/27 | 2 | 2 | .021652 | .014540 |
| .10 | 2 | 3 | .006121 | .003067 |
| 1/6 | 2 | — | .001015 | 0 |
| .20 | 3 | — | .000191 | 0 |
| .23 | 6 | — | 2.6973 × 10⁻⁸ | 0 |
| 3/13 | — | — | 0 | 0 |

These are absolute additions to
accuracy, so .01 means one percentage
point. At H=.23, full histories
require a final run of at least five.
A rule using only the last six can
earn 2.0655 × 10⁻⁸. The uniform
upper bound is below 3.276 × 10⁻⁷.
At 10%, useful evidence is still
possible even from parity alone.
The loss by a particular parity
pointer in [655](../655-window/)
does not imply an information limit.

## How fast the advantage disappears

The [near-cutoff tests](controls.csv)
give an indication. With full past
evidence and H below its cutoff by
10⁻⁴, 10⁻⁸ and 10⁻¹⁶, the first
useful lengths are 8,18,36. The
respective uniform upper bounds
are below 2.32 × 10⁻⁹,
4.75 × 10⁻¹⁹ and 4.66 × 10⁻³⁹.

Here is a direct derivation of the
rate. Let H* be the
cutoff, ε=H*−H positive and small.
Use u for the **exact** positive
fixed point of F and v for the
negative one. They are distinct
roots of

    HLz²+(1−H)(1−L)z−H=0.

At H*, u=2. For each nearby H,
put ρ=F′(u) and λ=q(1−H+HLu).
The two constants at H* are

| Evidence | ρ* | λ* | 1+log(λ*)/log(ρ*) |
| --- | ---: | ---: | ---: |
| Full | 34/91 | 7/30 | 2.47820… |
| Parity | 9/16 | 8/15 | 2.09254… |

The best possible gain, allowing
arbitrarily much history, is bounded
above and below by positive constants
times **ε raised to this exponent**.
The constants need not agree.

### Derivation

1. The roots, ρ and λ are smooth
   near the cutoff. Both starred
   constants lie strictly between
   zero and one. The gap u−2 is
   bounded above and below by
   positive multiples of ε. Indeed
   F(2)−2=3(2L−1)ε/(1−H+2HL).
   Apply the mean value theorem
   between 2 and u, using ρ*<1.
2. For a fractional linear map with
   these two fixed points, direct
   substitution gives

       (u−F(z))/(F(z)−v) = ρ (u−z)/(z−v).

   Start at either z=1 or z=F_K(u).
   Both stay strictly below two
   at the cutoff. Thus after j
   strongest observations the gap
   to u is bounded above and below
   by positive multiples of ρʲ,
   uniformly for H near H*. Crossing
   two takes log(ε)/log(ρ*)+O(1)
   steps from either start. Replacing
   ρ by ρ* here changes the count
   by O(ε |log ε|) before rounding.
   In particular n and the necessary
   run length calculated with u in
   place of U differ by O(1).
3. Since aⱼ/bⱼ=Fʲ(1), the recurrence
   gives bⱼ₊₁/bⱼ=λ+O(ρʲ). All
   ratios are bounded away from zero.
   Summing the logarithmic errors
   gives a uniformly bounded total
   since ρ stays below one by a
   fixed amount. Thus aⱼ and bⱼ
   are between positive constants
   times λʲ. At either crossing
   length, or one step later, λʲ
   is of order ε^[log(λ*)/log(ρ*)].
   Again the O(ε) change in λ
   contributes O(ε |log ε|) to
   the logarithm.
4. The upper bound using the exact
   u supplies another factor of
   order ε from 1−2/u. For a lower
   bound, use the run of n+1. Its
   odds exceed F(2), so the gain
   is at least bₙ₊₁(F(2)−2)/8.
   This supplies the same extra
   factor even when n steps only
   barely cross two.

## Verification and costs

Run `python run.py 658` and
`python -B experiments/658-ceiling/check.py --details`.
The [driver](ceiling.py) uses exact
fractions, the strongest run and a
tree of all length-eight histories
grouped by |d| or parity. The
[checker](check.py) rebuilds the
observation laws from q, uses
integer matrix powers, and maximizes
the fresh hit count directly over
labels at every final history mass.
All [20 tests](tests.csv) and ten
near-cutoff comparisons agreed with
the [plan](PLAN.md). Zero n denotes
impossibility. The gain columns use
10⁻⁸⁰ units, rounded down except
for the upper bound, rounded up.
The code checks finite arithmetic.
The limiting argument above has no
formal proof checker.

An implementation of the strongest
run rule needs a counter capped
at the chosen run length and the
appropriate observation test. It
does not need to retain the original
pairs. An optimal probability reader
needs the likelihoods, switch rate
and enough precision to distinguish
odds very near two. The cutoff
already grants all those resources.

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-658)
