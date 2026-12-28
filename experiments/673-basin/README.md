# 673 · Counting consecutive evens reaches the deterministic limit

**For any number of states, an
ordinary run counter works up to
the highest switching rate where
any deterministic parity memory
can help.** At the exact cutoff
the counter only ties the baseline.
It is the only recurrent graph
of that size that can reach the
tie in the high versus low decision,
up to renaming states.

The counter does this.

    predict high if count == k−1 else low
    if even(d):
        count = min(count+1, k−1)
    else:
        count = 0

This answers **when** a gain is
possible. A different graph can
earn more at lower rates, as in
[660](../660-counter/). With fresh
randomness, [666](../666-flux/)
shows a higher cutoff using the
same number of stored states.

| States | Deterministic cutoff | Fresh random updates |
|---:|---:|---:|
| 2 | No gain | .03703704 |
| 3 | .04695799 | .13483975 |
| 4 | .11916429 | .15652681 |
| 5 | .14441348 | .16311838 |
| 6 | .15539769 | .16537560 |
| 10 | .16568526 | .16664170 |

The entries are rounded switch
probabilities. A strict gain
requires a rate **below** the
exact cutoff. For example, at
15% switching a deterministic
reader needs at least six states.
Fresh random updates need only
four, but the useful state can
be very rare.

## Precisely what is allowed

Keep [663](../663-coin/)'s hidden
law A or B with equal initial
probabilities. The law flips with
fixed chance r∈[0,.5] between
queries. Each observation d=s−q
uses fresh label and noise draws
given that law. Even has chance
.6 under A and .4 under B.

Predict s using the current d
and the previous memory. Update
using only parity and the previous
memory. The two deterministic
successor functions E and O are
fixed. No extra clock or record
enters. Initial memory is independent
of the source. Compare expected
accuracy averaged over time in
the long run.

Low predicts sign d. High changes
the answers at d=−1,0,+1 to
0,+1,0. By 663, low alone earns
7/12. A better table exists
exactly when some occupied state
has **pre-query** odds of A
over B greater than two. At odds
two high and low give equal
reward. The restricted output
that adds .75 before fixed cuts
changes only two answers but has
the same cutoff.

## Why all-even paths matter

Take the state with the strongest
evidence of A. Trace back one
even step. Which states could
have reached it? Repeat. Each
new layer uses at least one more
state. Each even step can raise
the odds only by a known amount.
Odd steps give weaker evidence.
This suggests a chain with one
state per layer, and odd inputs
resetting all the way to the
beginning.

There is a catch. The backward
search can stop **before** it
contains all states. Its starting
odds might then already favor A.
The main work below bounds that
advantage. In particular a single
state outside the set could make
a difference unless we account
for how much the entire memory
can reveal about the current law.

## Cutoff and small sizes

Define the odds maps after seeing
an even or odd and allowing the
next law flip.

    g(z) = (3(1−r)z+2r)/(3rz+2(1−r))
    h(z) = (2(1−r)z+3r)/(2rz+3(1−r))
    L₀ = 1,  Lⱼ₊₁ = g(Lⱼ).

At saturation a run counter of
k states says exactly that the
last k−1 inputs were even. Its
odds are Lₖ₋₁. For 0≤r<.5, g
increases in z and g(1)>1. For
z≥1 it strictly decreases in r.
Thus Lₖ₋₁ increases with k and,
for k≥2, falls continuously from
(3/2)^(k−1) at r=0 to 1 at .5.
For k≥3 let rₖ be the unique
solution of Lₖ₋₁=2.

* One or two states never give
  a strict gain by [662](../662-cutoff/).
* For three states 662 proves
  the cutoff r₃ and identifies
  every equality case. Only
  graph 145, state 0 (tie mask 1),
  reaches odds two. Its even,odd
  pairs in zero-based state order
  are 01,21,01. The levels are
  states 1,2,0 in that order.
  Even advances with saturation
  at 0. Odd always resets to 1.
  Thus it is the run counter.

For k≥4 the desired upper bound
only needs the range

    .119 ≤ r ≤ 1/6.

Indeed L₃>2 at .119 and g(2)=2
at 1/6. The counter wins below
rₖ including at zero. Above 1/6
even unrestricted parity history
cannot help by [658](../658-ceiling/).
Equivalently, for r<.5 the
largest state odds Z satisfy
Z≤g(Z) by the averaging argument
below, while g(2)<2 for r>1/6
and g(z)/z decreases. At r=.5
the fresh law is independent
of all past observations.

## Proof for k≥4

Use r in the range above and
assume Lₖ₋₁≤2. It suffices to
study any closed communicating
class with at most k states.
Within a class all states can
reach each other. Both parities
and both subsequent laws always
have positive probability. The
joint chain on state and law is
therefore irreducible in that
class. Time averages cover periodic
chains too. The long-run reward
of a reducible machine is a
mixture of class rewards.

Write t(T)=(A_T,B_T)ᵀ for the
stationary probabilities of being
in T conditional on the current
law A,B respectively. Every
nonempty T has positive weights.
Let z(t)=t₁/t₂ denote its odds.
Each law has marginal probability
one half in the class. Define

    U = [ 3(1−r)  2r     ] / 5
        [ 3r      2(1−r) ]
    V = [ 2(1−r)  3r     ] / 5
        [ 2r      3(1−r) ].

Taking the preimages under the
two successor functions gives
the exact balance equation

    t(T) = U t(E⁻¹(T)) + V t(O⁻¹(T)).

For example, E⁻¹(T) contains all
states whose even successor lies
in T. Each contributes its full
mass times the corresponding even
probability before the law flip.
This step uses determinism.
Multiplication by U,V transforms
odds by g,h respectively. The
odds of a sum are a weighted
average of the odds, with weights
proportional to the second entries.
Ignore empty contributions.

Choose i with maximum odds Z.
Thus Z≤g(Z), because h(z)<g(z)
for z>0. Assume Z≥2 and write
R=Z/2≥1. We will show that this
forces R=1 and the counter graph.

### Follow the even predecessors

    T₀ = {i}
    Tⱼ₊₁ = Tⱼ ∪ E⁻¹(Tⱼ)

Stop at the first n for which
Tₙ₊₁=Tₙ. Necessarily n≤k−1.
Each member of Tⱼ except possibly
i has an even successor in Tⱼ,
since it reached i along a
positive number of even steps.
So E⁻¹(Tⱼ) equals Tⱼ₊₁ with
at most i omitted. Removing a
maximum-odds state never raises
the odds of a nonempty remainder.

Our target at each layer is

    z(t(Tⱼ)) ≤ R Lₖ₋₁₋ⱼ.                   (1)

We start at n and work backwards.
For any odds map M of a strictly
positive matrix and x>0,

    M(Rx) ≤ R M(x),

strictly if R>1. Indeed the
numerator grows by at most R,
the denominator never decreases,
and both comparisons are strict
for R>1.

Suppose (1) holds at j+1.
For Tⱼ the even contribution has
odds at most

    g(R Lₖ₋₂₋ⱼ) ≤ R Lₖ₋₁₋ⱼ.

The odd contribution has odds
at most h(2R)≤R h(2)<R g(1),
since before the law flip the
two odds would be 4/3 and 3/2.
Here j<n so Lₖ₋₁₋ⱼ≥g(1).
Averaging proves (1) at j, with
strict inequality if the next
layer was strict or an odd input
can enter Tⱼ. This uses strict
increase of g. We still have to
justify the initial bound at n.

### When the search stops

If S=Tₙ contains the whole class,
its odds equal one. Bound (1)
holds and can be tight only if
R=1 and n=k−1. Otherwise write

    s = t(S),   b = t(O⁻¹(S)),   w = t({i}).

No even edge enters S from outside.
Some odd edge must enter from
outside by irreducibility, so
b is positive. Let δ=1 when
E(i) lies outside S, otherwise 0.
Balance gives

    s = U(s−δw) + V b
    s + δ G w = Φ b
    G = (I−U)⁻¹ U
    Φ = (I−U)⁻¹ V
      = [ 6−2r  15r   ] / (6+13r).
        [ 10r   6+3r  ]

Since U has column sums at most
.6, G=U+U²+… . The odds of each
term applied to w are at least
Z by g(Z)≥Z and monotonicity.
Thus adding δ G w cannot lower
the odds of s. The row sums of
Φ are one. Its odds map φ is
strictly increasing because the
determinant is positive.

When n≤k−3 there are at least
two unused layers in (1). Then

    z(s) ≤ z(Φ b) ≤ φ(2R) ≤ R φ(2)
    φ(2) = (12+11r)/(6+23r)
         ≤ 13309/8737 < 281/181 ≤ L₂.

The upper estimate is at r=.119
and the lower estimate for L₂
is at r=1/6. Thus (1) is strict.
Only n=k−2 remains for proper S.

### One state outside

Each strict enlargement adds at
least one state. At n=k−2 a
proper S therefore has exactly
k−1 states and only one state c
outside. Its even successor stays
outside. Its odd successor must
lie in S. As Φ b≥s, componentwise

    b ≥ 1−s ≥ 1−Φ b,

where 1 is a column of ones.
If z(Φ b)≤1 we are done. Otherwise
b₁>b₂ since

    (Φ b)₁−(Φ b)₂ = ρ(b₁−b₂),
    ρ = (6−12r)/(6+13r) ∈ (0,.61).

Then (Φ b)₂≥b₂≥1−(Φ b)₂ so
(Φ b)₂≥1/2. To control the odds
we only need to bound the gap
b₁−b₂.

For each state l put

    m = (Aₗ−Bₗ)/(Aₗ+Bₗ).

This is the conditional mean of
the law sign, +1 for A and −1
for B. Average over states with
weights (Aₗ+Bₗ)/2. The largest
possible absolute probability gap
between the two laws over any
memory subset is their total
variation distance

    TV = Σ |Aₗ−Bₗ|/2 = E|m|.

Given the state, parity x=+1
for even or −1 for odd has
probability (1+xm/5)/2. Bayes'
rule and the subsequent flip give
the next law's conditional mean

    σ (m+x/5)/(1+xm/5),    σ=1−2r.

Squaring and averaging over the
two parities gives

    σ² [m² + (1−m²)²/(25−m²)]
    ≤ σ² (m² + 1/25).

The next memory state is a
function of the old state and
parity. Its conditional mean is
an average of those finer means.
Squaring after averaging cannot
increase the expected square.
By stationarity the next memory
has the same distribution, so

    E[m²] ≤ σ²(E[m²]+1/25)
    TV² ≤ E[m²] ≤ σ²/[25(1−σ²)] < .24².

The last estimate uses σ≤.762.
Since b describes a memory subset,
b₁−b₂≤TV. Consequently

    z(s) ≤ z(Φ b)
         ≤ 1 + 2ρ TV
         < 1 + 2·.61·.24
         < 17/13 ≤ g(1).

This is the strict bound needed
in (1) when n=k−2. All terminal
cases are covered.

### Equality forces the counter

At j=0 we now have

    2R = Z ≤ R Lₖ₋₁ ≤ 2R.

All inequalities must be equalities.
In particular Lₖ₋₁=2, the
terminal set is full, R=1,
n=k−1, and every layer has
equality in (1). Thus exactly
one state is added at each step
and all k states are in the class.

For every j<n the odd preimage
of Tⱼ must be empty because its
contribution would force strict
inequality. All odd arrows therefore
reset to the unique last state
outside Tₖ₋₂. Also E(i)=i.
Otherwise E⁻¹(T₀) omits i from
T₁. Removing i strictly lowers
the odds since T₁ has odds
Lₖ₋₂<2 while i has odds two.
This would make (1) strict at
j=0. Finally, each state added
at layer j>0 first reaches i
in j even steps. Its even arrow
must point to the unique preceding
layer's state. This is exactly
the saturating run counter.

Conversely that counter reaches
odds two at the cutoff. This
uniqueness concerns an occupied
state reaching **odds two**.
Many other machines can tie the
baseline by always predicting low.

## Independent checks and attempted counterexamples

Run `python3 basin.py` followed
by `python3 check.py --details`
in this directory with assertions
enabled. The [plan](PLAN.md)
specifies 16 challenge graphs at
each of six sizes and five rates.
They include cycles, proper terminal
sets, and generated machines with
a forced cycle using a mix of
even and odd arrows.

The driver solves all 2k flow
equations with one replaced by
normalization. It uses integer
elimination with exact division.
It grows sets by taking preimages,
checks their layer bounds on
the proof interval and verifies
the terminal matrix identity.
The checker reconstructs parity
weights from label and noise,
fixes the first joint weight
to one, and solves a reduced
system by integer row operations.
It normalizes after solving and
checks every original balance
equation. It obtains the sets
independently by following each
state forward on even inputs.

All [480 cases](tests.csv)
matched exactly.

| Terminal case | Count |
|---|---:|
| Full class | 238 |
| Proper at depth k−2, peak retained in even preimage | 35 |
| Proper at depth k−2, peak omitted | 30 |
| Other proper sets | 177 |

For example, at k=4 in graph 3
the maximum occurs at state 2
and its even successor is 3.
The terminal set is {0,1,2}.
Assuming that all members remain
inside on even inputs would break
the argument. The δ term handles
exactly this case.

Both methods check the endpoint
constants by rational arithmetic.
The checker verifies the second
moment bound on every distribution
and the sign on both sides of
each of [17 cutoff brackets](controls.csv)
through k=64, in units of 10⁻²⁴.
The finite tests challenge the
reasoning. The general conclusion
for k≥4 rests on the proof above.
The small-state result uses the
exact finite certification in 662.

[Topic guide](../../FORGETTING.md) · [Sources and methods](../../SOURCES.md#study-673)
