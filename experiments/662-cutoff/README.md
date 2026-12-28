# 662 · Counting evens reaches the four-state limit

**No four-state reader with the
specified parity memory can keep
an advantage from the cutoff near
11.9164% through 50% switching.** Below
that cutoff a counter of three
consecutive evens works. At 10%
another machine earns slightly
more. The two objectives differ.

| Available states | Switch probabilities allowing a strict gain |
|---:|---|
| 1 or 2 | None |
| 3 | 0≤r<α, where .046957<α<.046958 |
| 4 | 0≤r<β, where .119164<β<.119165 |

These are computer-assisted exact
cutoffs. They apply also to the
restricted output that chooses
between adding zero and .75 to
the current score before two cuts.
Larger memories are a separate
question. [658](../658-ceiling/)
puts the parity limit with unbounded
memory at 1/6.

## Question

[660](../660-counter/) tested every
deterministic update through four
states at three switch probabilities.
That leaves open whether a different
machine might still gain at an
untested rate. Here r varies over
the full interval [0,1/2].

Use the same two equiprobable laws.
The generator flips after every
pair with probability r independently.
Predict s=−1,0,1 from the current
d=s−q and the state just before
this pair. Only the parity of d
can enter the next state. We allow
any fixed deterministic transition
and any fixed output table, with
no clock used as extra memory.
Initial memory is independent of
the generator. We compare long-run
expected accuracy averaged over
time with 7/12 from sign d.

## Lower bounds from counting evens

Count consecutive even observations
and saturate at j. Use the high
policy of 660 at saturation, low
otherwise. The machine needs j+1
states. Let aⱼ and bⱼ be the
probabilities of j preceding evens
conditioned on the current law
A and B. Start a₀=b₀=1. Even has
probability 3/5 in A and 2/5 in B.
Conditioning on the previous law
gives

    5aⱼ₊₁ = 3(1−r)aⱼ + 2r bⱼ
    5bⱼ₊₁ = 3r aⱼ + 2(1−r)bⱼ.

The full high policy earns
(aⱼ−2bⱼ)/8 above the baseline.
The restricted version that adds
.75 before ordinary cuts earns
(aⱼ−2bⱼ)/12. Both require a
positive difference. Expanding,

    25(a₂−2b₂)  = 1−22r+15r²
    125(a₃−2b₃) = 11−109r+149r²−75r³.

Both polynomials decrease strictly
on [0,1/2]. Define α, β as their
respective unique roots there.
These two counters give explicit
gains below their thresholds,
including at zero. No knowledge
of the actual r is needed to
execute either program.

## Upper bounds over all machines

Fix r>0. By 660, any long-run
reward is a mixture over closed
recurrent classes of the memory
graph. Each such class is strongly
connected. Within it the joint
chain on memory and law is
irreducible because either parity
and either subsequent law are
possible on every step. Time
averaging admits periodic chains.
We can therefore test all strongly
connected graphs of sizes up to
the state budget.

Call the stationary weights of
memory i and regimes A,B respectively
Aᵢ and Bᵢ. They need only share
a positive normalization. As in
660 the reward-maximizing choice
is low at every d unless some
state has Aᵢ>2Bᵢ. In that state
one can change the low answers at
d=−1,0,1. Each change gains 10
units out of 120 under A but
loses 20 under B. At other d
there is no better answer. Since
the answer has no effect on the
update, checking each state for
this inequality suffices even if
the output table is designed
separately for every r.

### From a graph to polynomials

For k memory states, form the
2k by 2k column transition matrix
P(r) of the joint chain. Each
column corresponds to a memory
state and one law. Send the even
and odd probabilities along their
arrows, splitting each by 1−r,r
between the same and opposite law.
Then

    M(r)=5(I−P(r))

has integer polynomial entries
of degree at most one. Its columns
sum to zero. Each diagonal
cofactor, the determinant deleting
one row and its matching column,
has degree at most 2k−1.

For r>0 irreducibility gives rank
2k−1 with left kernel spanned by
the all-ones row. From the adjugate
identities, every row of adj(M)
is constant and each column lies
in the right kernel. Thus the
diagonal cofactors assembled as
a column form a stationary vector
up to normalization. At r=0 the
two hidden laws decouple and the
rank falls by at least one more.
All cofactors vanish there.
Divide each by the common factor
r to get polynomial weights of
degree at most 2k−2.

The [driver](cutoff.py) reconstructs
these weights by integer determinant
evaluation and Lagrange interpolation
at r=1 through 2k−1. Values outside
the probability range are ordinary
polynomial evaluations. The
[table](tests.csv) records every
coefficient. We verify that the
total weight stays strictly positive
on [0,1/2], fixing the orientation
of the inequalities.

### Why r=0 needs separate treatment

In a strongly connected memory
graph each fixed law separately
gives an irreducible chain on
memory. At r=0 the polynomial
weights are still stationary with
equal positive totals for A and B
by continuity. They therefore give
the equal mixture of the two
conditional stationary distributions
as required.

For a reducible memory at r=0,
entry into a closed class might
itself reveal the permanent law.
We only need an impossibility
argument at zero for up to two
states. If both states are closed
singletons, the choice comes from
the independent initial state.
If there is just one closed
singleton, it eventually absorbs
all paths under either law.
Neither allows a lasting gain.
The remaining two-state graph
case is strongly connected. At
three and four states the run
counters already prove existence
of strict gain at zero.

### Why no machine slips through between samples

For each state the target margin
is f=2Bᵢ−Aᵢ. For k=1 or 2 we
prove f>0 on [0,1/2]. For k=3
or 4 use L=.046957 or .119164
respectively, just below α or β.
Use one of two certificates.

1. Prove f>0 on [L,1/2].
2. Factor f exactly as the negative
   of the corresponding counter
   polynomial above times a
   polynomial strictly positive
   on [L,1/2]. This allows equality
   exactly at the claimed cutoff.

To prove strict positivity of a
polynomial g of degree m, write
the interval endpoints as a/c,b/c
with c>0. Form the integer
polynomial

    [c(1+t)]ᵐ g((a+bt)/(c(1+t))).

As t goes from zero to infinity
the argument covers the interval
up to its right endpoint. Strictly
positive coefficients guarantee
the desired sign, including the
right endpoint by the degree-m
coefficient. Every check passed
without subdivision. The cutoffs
are ordered, so smaller classes
remain covered when embedded in
larger machines.

| k | Strongly connected graphs | Up to renaming | State margins checked | Ties at threshold, by code and state |
|---:|---:|---:|---:|---|
| 1 | 1 | 1 | 1 | None |
| 2 | 9 | 6 | 12 | None |
| 3 | 296 | 52 | 156 | 145, state 0 |
| 4 | 20,958 | 892 | 3,568 | 6609, state 0 |

Here a tie means equality of
high and low rewards. Codes use
the [660 convention](../660-counter/).
Code 145 has base-three digits
012101 and code 6609 has base-four
digits 01213101. Reading the
digits in even, odd pairs shows
both are precisely the saturating
run counters under renaming. They
alone reach equality in their
size classes. A tie gives **no
strict gain**. The result does
not say these machines maximize
gain at each smaller rate.

## Independent verification

Run `python3 cutoff.py` and
`python3 check.py --details` in
this folder with standard Python
and assertions enabled. The
[plan](PLAN.md) predates the
continuous search. The [machine
summary](controls.csv) gives
labeled multiplicity and the tie
mask for each representative.

The driver checks reachability
both ways from state zero and
minimizes the transition code over
all permutations. The checker uses
ordered discovery from every root.
It reconstructs parity probabilities
from the fresh noise and label
weights. It verifies polynomial
stationarity and normalization at
2k distinct integer arguments
0,−1,…,−(2k−1), disjoint from
the interpolation nodes. The
identities have degree at most
2k−1, so agreement there is exact
for every r.

For normalization the checker
replaces the last row of M by
ones. Its determinant is the sum
of the original diagonal cofactors
by expansion along that row and
the constant rows of the adjugate.
This identity also holds at
singular exceptional parameters
by polynomial continuation. The
checker computes that determinant
by grouping signed permutations
by column subset. It requires
equality to r times the stored
total weight.

Finally the checker builds the
two threshold polynomials from
the run recurrence. It checks
their endpoint brackets and
monotonicity. For each required
positive polynomial it checks
positive endpoints and applies
Sturm's theorem. The sign-change
counts of the polynomial, its
derivative and successive negative
remainders must be equal at the
two endpoints, ignoring zeros.
This excludes any interior real
root. All 3,737 state margins and
951 machine records passed both
calculations. These exact arithmetic
checks cover the finite-state
model. They are not a proof about
other update rules, clock memory
or uncontrolled physical storage.

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-662)
