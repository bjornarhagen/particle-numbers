# 666 · Random counts can reach higher switching rates

**A counter that skips some evens
can succeed where every deterministic
machine of the same size fails.**
Three states at 10% switching are
one example. Skipping evens makes
reaching the top stronger evidence
of a long run. It also makes
reaching the top much rarer.

## Is the benefit worth the cost?

At three states and 10% switching,
the [exact results](tests.csv)
give these rounded values. The
gain counts extra correct answers
per million queries in the long run.
The wait starts at zero and ends
at the first update reaching the
top. The first high prediction
comes one query later.

| Chance of advancing on an even | A-to-B odds at top | Gain per million | Mean wait | Hit by 128 updates |
|---|---:|---:|---:|---:|
| 1 | 1.774 | −5,250 | 6.2 | >99.99% |
| 1/2 | 1.989 | −113 | 15.9 | 99.98% |
| 1/4 | 2.142 | +506 | 46.1 | 94.27% |
| 1/8 | 2.234 | +259 | 150 | 57.54% |
| 1/32 | 2.313 | +25.84 | 1,982 | 6.17% |
| 1/256 | 2.337 | +.46 | 119,211 | .106% |

At p=1/32 the gain is exactly
5031/194675912, about one extra
right answer per 38,695 queries.
At p=1/4 the weaker evidence
arrives often enough to give
about one extra per 1,976. These
are expectations. The machine
receives no feedback telling it
when an answer helped.

At six states and 16% switching
the 1/32 rule waits an average
of **50.3 million updates** to
reach the top. It gains about
one extra right answer per 5.26
billion queries. A proof that
some positive gain exists may
have little practical value.

## What counts as memory

Take [663](../663-coin/)'s task.
An initially equiprobable hidden
law A or B flips with probability
r∈[0,.5] between queries. Given
the law, each new observation
d=s−q uses fresh draws of label
s and noise q. The chance of
even d is 3/5 under A and 2/5
under B.

The reader predicts s using the
current d and one of k states.
It then updates the state using
only the old state, parity of d
and fresh independent randomness.
Initial memory is independent of
the law. The program is the same
on every query. The reward is
long-run expected accuracy averaged
over time.

Low predicts sign d and earns
7/12 overall. High changes the
answers at d=−1,0,+1 to 0,+1,0.
As proved in 663 the best answer
is low unless the **pre-query**
odds of A over B exceed two. At
higher odds high is optimal.
At equality both tie. No better
output table exists. So a strict
gain is possible precisely when
some state with positive weight
has odds greater than two.

## A simple construction

Let m=k−1. Start at zero and
predict high only at m. Then

    if odd(d):
        count = 0
    else if fresh_coin(p):
        count = min(count + 1, m)
    # On a failed coin toss keep the old count.

For j≥1 let tⱼ be a two-entry
column of stationary chances
that count≥j given the current
law A,B respectively. Put

    U = [ 3(1−r)   2r     ] / 5
        [ 3r       2(1−r) ]
    t₀ = (1,1)ᵀ.

The previous law has conditional
chances 1−r,r of being the same
or different. To reach at least
j, the previous d had to be even
and either a coin succeeded at
level ≥j−1 or it failed at
level ≥j. Consequently

    tⱼ = U [p tⱼ₋₁ + (1−p)tⱼ]
    tₘ = [p(I−(1−p)U)⁻¹ U]ᵐ t₀.

The inverses exist since the
column sums of U are at most .6.
Any p>0 gives a positive chance
of reaching each level under
either law. An odd resets, so
the initial count has no lasting
effect. For tₘ=(a,b)ᵀ the top
odds are a/b. The signed gain
of this program is (a−2b)/8.
It becomes (a−2b)/12 using just
the +.75 shift of 663. The sign
is identical.

As p tends to zero from above,
tₘ/pᵐ tends to Gᵐ t₀ for
G=(I−U)⁻¹ U. Multiplication
by G transforms a ratio z of
first to second component into

    f(z) = ((9−3r)z+10r)/(15rz+4+2r).

Call the m-fold iterate at 1
Fₘ(r). Whenever Fₘ(r)>2 some
small enough **positive** p
therefore gives a strict gain.
At p=0 the counter stays at
zero and nothing is gained.

## Why a different machine cannot go further

Here is the general upper bound.
Take 0<r<.5 and look at any
closed communicating class of
the memory graph. Within it each
state can reach every other.
Both parities and both possible
next laws have positive probability
at every step. Hence the joint
chain on memory and law in that
class is irreducible. Periodicity
does not affect time averages.
Long-run reward is a mixture of
class rewards. It suffices to
bound each class separately.

Write Aᵢ,Bᵢ for stationary memory
probabilities given law A,B.
Both lists sum to one. Each
state has positive weights and
its odds zᵢ=Aᵢ/Bᵢ are finite.
Order states by increasing odds.
The smallest odds are at most
one and strictly below one if
the odds vary.

### Cut the list between two adjacent odds

Suppose the odds at the cut are
z<t and t>1. Let T contain the
upper group. Write A_T and B_T
for its weights. Let in_A,out_A
denote the amounts that enter
and leave T in one update under
law A, measured before the law
can flip. Likewise for B.
Inverting the law mixing matrix
as in 663 gives, with λ=r/(1−2r),

    in_A−out_A = λ(A_T−B_T) = out_B−in_B.

For any transition into T the
starting odds are at most z. The
ratio of parity probabilities
in A and B is at most 3/2.
Given state and parity the same
randomized transition rule applies
in both laws. Hence

    in_A ≤ 1.5z in_B
    λ(1+1.5z)(A_T−B_T) ≤ 1.5z out_B−out_A.

For each state i in T, its part
of the right side divided by Bᵢ
is

    (.6z−.6zᵢ) eᵢ + (.9z−.4zᵢ) oᵢ,

where eᵢ,oᵢ are chances of leaving
T on an even or odd. The first
term is nonpositive. Because
A_T−B_T≥(t−1)B_T>0 the second
coefficient must be positive
somewhere. Thus .9z−.4t>0.
Bounding every odd exit probability
by one and dividing by B_T gives

    λ(1+1.5z)(t−1) ≤ .9z−.4t.

Rearrange to get exactly **t≤f(z)**.
This step allows arbitrary jumps,
resets and randomized transitions.

### Iterate the bound

For 0<r<.5 the function f is
strictly increasing in z and
f(1)>1. For instance the matrix
of its coefficients has determinant
(1−2r)(36+78r)>0. Thus Fⱼ
strictly increases with j from
F₀=1. If the odds vary, the
smallest is strictly below F₀.
Inductively the next is strictly
below Fⱼ if the previous one
is below Fⱼ₋₁. For a strict jump
above one use the cut inequality.
For equal neighbors or odds at
most one the bound follows
immediately. Constant odds must
all equal one.

Therefore with up to k states,
k≥2, every odds value is **strictly
below Fₖ₋₁(r)**. The counter
approaches this bound but never
attains it for positive switching
below .5. Even the equality
Fₖ₋₁(r)=2 leaves no possible
positive gain.

At .5 memory is independent of
the fresh law. One state can
never help. At r=0, Fₘ(0)=(9/4)ᵐ
already gives existence for every
k≥2 by the construction. We do
not need to assume the class
entered by a reducible machine
is independent of a permanent
law at r=0.

## The cutoffs

For z≥1, f(z) strictly decreases
as r increases. This follows
also from the equality version
of the cut inequality since λ
increases and f(z)>1 for r<.5.
The iterate Fₘ falls continuously
from (9/4)ᵐ to 1. For k≥2 let
rₖ be the unique solution of
Fₖ₋₁(rₖ)=2. A strict gain is
possible **exactly for r<rₖ**.
For k=2 this gives the 1/27
cutoff of 663.

| States | Randomized cutoff | Consecutive evens |
|---:|---:|---:|
| 2 | .03703704 | No gain |
| 3 | .13483975 | .04695799 |
| 4 | .15652681 | .11916429 |
| 5 | .16311838 | .14441348 |
| 6 | .16537560 | .15539769 |
| 10 | .16664170 | .16568526 |

These values are rounded. The
[brackets](controls.csv) give
48 decimal places rounded down.
The final column is the p=1
counter. Its odds map is

    g(z) = (3(1−r)z+2r)/(3rz+2(1−r)).

This map is also increasing in
z for r<.5, decreasing in r
for z≥1, and g(1)>1 below .5.
Its m-fold iterate at 1 gives
the run threshold by comparison
with two. [662](../662-cutoff/)
shows this threshold is optimal
among deterministic parity rules
for at most four states. The
[later proof](../673-basin/)
covers larger deterministic
machines. This study proves a limit
on **where** a gain exists. It
does not optimize its size for
more than two states.

### How the limit approaches 1/6

Both maps have the same fixed
points u>0 and v<0 for 0<r<.5,
the roots of

    3r z²−(1−r)z−2r=0.

In this range increasing iterates
from 1 converge to u, since u
bounds them above and is the
only positive fixed point. As
r rises, u falls through 2 at
r*=1/6. Thus rₖ increases to
1/6, consistent with the parity
ceiling of [658](../658-ceiling/).

For the random cutoff one can
also give the speed of convergence.
Write ρ=f′(u). Direct substitution
for this fractional linear map
and iteration give

    (u−Fₘ)/(Fₘ−v) = ρᵐ (u−1)/(1−v).

At r* the values are u=2, v=−1/3,
ρ=3/8 and du/dr=−72/7. At rₖ,
Fₘ=2 so u−2 is ρᵐ times a
factor tending to 7/4. Since ρ
is smooth and bounded above by
some c<1 near r*, the gap
r*−rₖ is O(cᵐ). In particular
m times the change in ρ tends
to zero. We may therefore replace
ρᵐ by (3/8)ᵐ to leading order,
obtaining

    1/6 − rₖ ∼ (49/288)(3/8)^(k−1).

## The price of waiting

For fixed k,r, stationary top
probability π=(a+b)/2 scales as
pᵐ when p is small. Below the
cutoff the signed gain also scales
as pᵐ. Compare a fresh counter
starting at zero to a stationary
one on the same law and the same
future observations and coins.
The fresh count never exceeds
the stationary one. Therefore
the chance of first hitting the
top by update n is at most nπ
by summing over updates. Taking
n near 1/(2π) shows the expected
wait is at least of order p⁻ᵐ.
In each block of m queries the
chance of m successful evens
is at least (.4p)ᵐ regardless
of the past. This gives the
upper bound m/(.4p)ᵐ and proves
the claimed order of growth.
The wait generally differs from
1/π, since activations cluster.

The construction also needs
independent coins, a counter
with k states, parity detection
and a preset output table. A
chance 2⁻ˢ can use s fair bits
per attempt or stop at the first
failure. This proof gives no
analogue circuit or resource
advantage for physical waves.
Other history inputs, clock
signals or storage in the random
source change the question.

## Exact verification

Run `python3 flux.py` then
`python3 check.py --details`
with assertions enabled in this
directory. Both calculations
agreed on all 450 cases and 14
threshold pairs in the [plan](PLAN.md).

The driver computes tₘ and
propagates integer masses forward
for 128 updates, dropping those
that first hit the top. For
expected wait let wᵢ be the pair
of mean remaining updates from
level i under A,B. Write V for
U with even probabilities 3/5,
2/5 replaced by 2/5,3/5. Then

    wₘ = 0
    wᵢ = 1 + (1−p)Uᵀ wᵢ + p Uᵀ wᵢ₊₁ + Vᵀ w₀.

Working backwards expresses each
wᵢ as a constant plus a matrix
times w₀. Solve the two equations
at level zero and average equally
over starting laws.

The checker rebuilds parity and
reward weights from all s,q.
It solves the full chain on law
and count for stationary weights,
then solves for waits after removing
the top states. It computes the
128-step survival probabilities
backwards. Both implementations
check the first possible activation.
For cutoff brackets the driver
bisects using f,g. The checker
reconstructs U and G from event
counts and checks the signs on
both sides by integer arithmetic.
The universal upper bound comes
from the argument above, beyond
the finite table checks.

[Topic guide](../../FORGETTING.md) · [Sources and methods](../../SOURCES.md#study-666)
