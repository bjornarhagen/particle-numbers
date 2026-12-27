# 145 · Can a different nonlinear reading fix the blind spot?

[140](../140-blind/) found pairs of rings with identical cubic histories
at a particular retention. Can a different power, a threshold or a whole
histogram recover the difference? This follow-up was prompted by a question
about the only changed interiors at the first distinguishing width. The
formulas below were derived before scoring.

## Fix the experiment

Take positive integers a<b<c, set m=b+c, d=m−a and n=3m. Use the two gap
lists from 140. We split the marks into two types for the proof. The input
bits x are still one at every mark and zero elsewhere.

| Ring | Type A | Type B |
|---|---|---|
| X | 0, c, m+c | c+a, m+c+a, 2m+a |
| Y | 0, m, m+c | a, m+c+a, 2m+a |

Let β be the unique root in (0,1) of f(r)=1−r^(b−a)−r^b+r^d. At site i
the register of length t reads

    hᵢ(t) = Σ_{0≤j<t} β^j x_{i−j}.

All subscripts are cyclic. The observer has the list of values over all
starts, with multiplicities but without the positions.

## Prediction 1 · Every single-time histogram agrees

Use the infinite register vᵢ = xᵢ + β v_{i−1}. There is a unique periodic
solution since 0<β<1. Then hᵢ(t)=vᵢ−β^t v_{i−t}. The equation f(β)=0
implies

    A = 1/(1−β^c),   B = 1/(1−β^b) = A β^(a−b) = 1+β^a A.

These are the values of v immediately after the two types of mark. Indeed
the gaps for A→A, B→B, A→B, B→A are c, b, a, d respectively. Each target
value equals one plus its predecessor multiplied by β to the gap power.

Every v is A β^j with a−b ≤ j ≤ c−1. Let J_j(i) indicate exponent j,
and let U,V be the indicators of A and B marks. Without a source the
exponent increases by one. At A the next exponent would have been c, and
at B it would have been a. Hence

    J_j(i) − J_{j−1}(i−1) = U(i)([j=0]−[j=c]) + V(i)([j=a−b]−[j=a]).

Starting below a−b, this expresses each J as a sum of shifts of U and V.
For example U(i)=J_{c−1}(i−1) and V(i)=J_{a−b}(i).

The ordered lag counts agree on X and Y **for every pair of types**.
The two A sets reflect about the map x↦m+c−x. The B sets reflect about
x↦c+2a−x. This proves the within-type equalities. For either ring the
multiset of B minus A is

    a, a, c+a, m+a, m+c+a, 2m+a, 2m+a, m+a−c, 2m+a−c.

The counts in the opposite direction follow by reversal. Each two-point
count of J's is a linear combination of these same ordered lag counts.
Thus **the two-register steady distributions agree at every lag**.
Taking vᵢ−β^t v_{i−t} proves the finite-register claim for every t,
including repeated laps. This covers sums or averages of any single
function applied identically at each site at each time. It assumes no
record of which reading came from which site at a different time.

## Prediction 2 · A mixed cubic sees the difference at the first opportunity

Let s=a+m+1. For fixed t with 1≤t<s retain hᵢ(t) and hᵢ(s) from the
**same** site. We predict that the joint histogram distinguishes X and Y
exactly for a<t≤m. Even the difference of sums

    Δ(t) = Σ_i hᵢ(s)² hᵢ(t) on X − the same sum on Y

should work throughout that interval.

To see why, count consecutive runs of gaps with a specified starting
mark. Counts for one and two gaps agree. The two common strings of three
gaps are abd and dca. The others are

    X only    cad  ada  dab  bdc
    Y only    adc  cab  bda  dad.

The least weight among the changed strings is a+m, attained by ada and
cab. Every longer string contains a changed triple of gaps since the two
common ones cannot follow each other with two gaps of overlap. Thus every
binary word count agrees through width s−1 by the [gap argument](../126-gaps/PLAN.md#replace-positions-by-six-positive-distances).
No paired measurement within that width can separate the rings.

At width s, among words with both endpoints marked, X has one extra word
with interior marks at delays a,m from the most recent bit. Y has one
extra word with delays b,a+b. All other such words agree. Given an
interior, the counts of each first and last bit are fixed by the shorter
words. Thus the change over the four possible endpoint assignments is
+1 for like bits and −1 for unlike bits at X's extra interior, with signs
reversed at Y's. The full interior contribution to hᵢ(s) is the same
in both words by f(β)=0.

At the earlier reading the interior difference is

    D(t) = β^a [t>a] + β^m [t>m] − β^b [t>b] − β^(a+b) [t>a+b].

When D(t)=0 even the joint histogram agrees, by cancelling the two
interiors separately for each pair of endpoint bits. Otherwise let the
most recent and oldest endpoint bits be u and w, so hᵢ(s) has the form
u + constant + β^(s−1)w. The four signed terms of its square sum to
2β^(s−1). Since the two earlier readings at these endpoints differ by
D(t), the prediction is

    Δ(t) = 2 β^(s−1) D(t).

D(t) is positive for a<t≤a+b and equals −β^m for a+b<t≤m. It is zero
elsewhere. Shuffling the sites between the two times independently removes
the information on average. The product of the two marginal averages
must agree. No forecast about a single random shuffle is implied.

## Checks and attempts to break the predictions

Use all 20 choices with 3(b+c)≤30, plus (6,8,10) and (1,2,55). The first
extra example has a common spacing. The second lies close to the limiting
retention of 140. Use integer arithmetic to avoid mistaking underflow for a
tie. For every case do the following.

1. Verify the four lag comparisons and the steady exponent equations.
   Check the agreement of single-time multisets for t=1,…,2n+1. One
   implementation should use steady exponent pairs. The other should form
   the register polynomials from the bits. Equality of remainders modulo
   f is a sufficient test for equality at β. To compare using the steady
   representation, multiply by r^(b−a)(1−r^c), nonzero at β, before
   taking remainders. Compare the multisets including repeats. We do not
   infer inequality at β merely from unequal remainders.
2. Check the changed word list and all t=1,…,s−1. Verify the mixed cubic
   formula modulo f. Identify the sign by the displayed powers and
   inequalities, and check the zero cases also as joint multisets after
   the same scaling. A difference at a predicted tie or a missing predicted
   mixed term rejects its claim.
3. Change retention to 1/2. Predict that the ordinary histogram and the
   sum of cubes now first distinguish at s. Keep the original retention
   but use only separate marginal means of hᵢ(s)² and hᵢ(t). Predict a
   tie. For a competing cubic mechanism, use the two all-triple ties from
   [134](../134-six/) at lengths 12 and 24. Even at 1/2 every mixed cubic
   should fail. The full histogram there should first differ at width 5
   and 9 respectively, since a half-weight register encodes the word
   injectively.

Save the single-time checks in `histories.csv`, the paired widths and
mixed cubic results in `delays.csv`, and the controls in `controls.csv`.
The finite checks support the derivation. The general result uses the
written identities. The second prediction concerns the first possible s
and a common endpoint, without noise or unknown clock offsets.
