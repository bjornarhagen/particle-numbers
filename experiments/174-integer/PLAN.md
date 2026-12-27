# 174 · Can a single launch use only unit copies?

[169](../169-probe/) builds the turn count at tick 2,100 into the
complex mean at tick two of a modified launch. In one filter family
the reciprocal golden ratio cancels an unwanted term. Another family
works with a different quadratic irrational. Can we avoid every
irrational weight? We have a proposed construction. Test how simple
it can be, and search for better ones before attaching significance
to any preferred number.

## Allow one more slot

Use the exact grid, calibration and group family of 169. Number slots
forward. A group has offsets 0,2,6 (+) or 0,4,6 (−). Successive starts
are 11,…,18 slots apart, all gaps and signs independent around the
ring. Let W be the **original** launch's winding at tick 2,100.
Observe I, the imaginary part of the complex spatial mean at tick
two of the **modified** launch.

Use weights a_j in {−1,0,1} on offsets 0,…,w−1, balanced so their sum
vanishes. Let x be the binary mark mask. The [tick two formula](../169-probe/PLAN.md#why-tick-two)
gives an integer-valued measurement

    Z = I/K = −(1/6) Σ_i y_i³,    y_i = Σ_j a_j x_{i+j},
    K = 6 H G³ A₃/n.

Indeed the background cancels and Σ_i y_i=0. Each integer y satisfies
y³≡y modulo six. We require Z=λW for every ring in the stated family
with one common nonzero scale λ. Any such λ must be an integer, since
W=1 occurs. This requirement fixes the rule for processing the output.
A failure leaves open more general measurements or decoders.

Consider the following list spanning eleven consecutive slots.

| Offset | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Weight | +1 | +1 | 0 | +1 | 0 | 0 | 0 | −1 | 0 | −1 | −1 |

The filter changes sign upon reversal. Subtracting the reflected
measurement and dividing by two therefore leaves Z unchanged.
This eliminates all terms that involve at most two distinct taps
because the pair counts are reflection invariant.

Only six triples in this support fit the allowed geometry. Ordered by
their first tap they include

    (1,3,7),   (1,3,9),   (1,3,10)

and their reflections around 5. Every other triple contains a distance
one or three between successive chosen marks. These distances are
impossible. Inside a group, pair distances are 2,4,6. Between groups
the shortest gap is five. The displayed triples each contribute with
sign + after the leading minus in Z, and the reflected ones with sign
−. In the notation of [148](../148-mixed/), this gives exactly
Z=c₆+c₈+c₉=W. Check every one of the twenty possible support triples
and challenge the formula independently.

## How few copies?

Here the support can span at most eleven slots. Suppose there are k
nonzero taps. Compare a single forward group repeated at spacing g
to its reflected version. Only terms with three different taps affect
the difference. A given three-tap subset of the support contributes
at most one unit to that difference in the cases below. To see this,
fix the two successive distances. Each case can occur at most once
per period since the three distances around the period {2,4,g−6}
are all different. There are no repeats of the same physical tap
at these widths.

* At g=15 only successive distances (2,4) and (4,2) can fit. We need
  a difference 2λ.
* At g=13 those two terms persist unchanged. Only (2,7) or (7,2) can
  cancel them to give zero.
* At g=12 a cancellation instead needs (2,6), (6,2), (4,6) or (6,4).

These are disjoint lists. Thus k choose 3 is at least 6 times |λ|.
It follows that k≥5. Since balance makes k even, six taps are necessary.
This argument only covers the stated range of widths.

## How short?

Less than ten slots cannot distinguish the two [rings in 148](../148-mixed/).
They have identical word counts through width nine and different W.
A width-ten **odd** filter, changing sign under reversal, would have
the form of [169's five-coefficient calculation](../169-probe/PLAN.md#one-modified-launch)
after a possible global sign change. Its first five weights are
1,b,c,d,e. Necessary equations are

    k₆=k₈=k₉=−c≠0,        k₇=k₄₅.

They follow by considering single forward groups at spacings 15,12,13,
11 respectively. Since k₈=−b(c+d), ternary weights require b=1 and
d=0. Then k₆=−ce forces e=1. The remaining equation c²+c=1 has no
solution in this alphabet. Thus width eleven is necessary and sufficient
for an odd filter. A rational odd solution at width ten with other
magnitudes is outside this claim.

Predict that even dropping odd symmetry cannot save a slot under
balance and ternary weights. Also predict |λ|=1 for all successes.
Look for counterexamples. Keep reflected filters distinct unless
they agree up to an overall sign.

## A test for all orders and lengths

For signs σ,τ in {−1,+1} place their groups at slots 0,g. Every
term of Z starting in slots 0 through g−1 uses only those two groups.
Call the resulting partial sum Z(σ,g,τ). By [148](../148-mixed/), the
turn contribution on that edge is

    w(σ,g,τ) = (σ+τ)/2 · [g≠12 and g≠13].

Write R(σ,g,τ)=Z(σ,g,τ)−λ w(σ,g,τ). On every closed sequence of
edges the residuals must sum to zero. This is equivalent to the
following finite checks.

1. For equal signs every residual vanishes. The one-group ring with
   forward sign at spacing fifteen fixes λ.
2. For mixed signs every residual on + to − is a common constant and
   every residual on − to + is its negative. Necessity follows from
   all two-group cycles with two arbitrary gaps. Sufficiency follows
   because each sign change is balanced on a closed list.

## Tests

Use exact integer arithmetic for the counts. Enumerate all balanced
lists with widths two through eleven, first coefficient +1, last
coefficient nonzero, every other coefficient in {−1,0,1}. Save counts
by width and number of nonzero taps in `census.csv`, and every success
with λ in `filters.csv`. Test all 32 edge types. Independently use
one-group and two-group rings sufficient to check the two conditions
without assigning edge scores.

Use `probes.csv` to test the proposed six-tap design and the three
balanced deletions of a reflected pair of nonzero weights. For each
deletion predict failure on at least one of the sixteen one-group tests,
even allowing a different nonzero common scale. Include both 69-slot
examples in 148. Test also the outsider with marks 0,1,3 on 27 slots.
All c₆,c₈,c₉ vanish there but we predict Z=−1 since the three positive
taps match the outsider. The rule for W has no known force on that ring.

Finally retain [169's physical gain](../169-probe/PLAN.md#why-tick-two)
per copy. Compare the spacing of I per integer for the chosen design
with that of 169's golden filter. The ratio should be exactly the golden
ratio because the integer design has unit output scale. Check with
rational bounds that K at n=69 is strictly between 10⁻⁷ and 2×10⁻⁷,
so rounding I to seven decimal places suffices there and six places
can lose two turns. This comparison fixes the gain per copy. It makes
no claim about equal energy of different modified launches.
