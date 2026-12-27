# 169 · Ask the wave about another launch

Can an early reading of the actual nonlinear recurrence recover the triple
information in [162](../162-history/)? How many modified launches would
recover the turn count at tick 2,100 in [148](../148-mixed/)? These are
**active tests**. We can combine shifted copies of the input before
launch and measure the complex spatial mean with a known phase reference.
Our target is the winding of the original launch. Its trajectory and its
information content are unchanged by what we do on the test rings.

## Why tick two?

Use n slots, 128 samples each, and the [119 pulse](../119-launch/PLAN.md)
p(z)=t³(10−15t+6t²) with t=min(z+1/2,128−z−1/2)/64 for z=0,…,127.
Write A_j for the mean of p^j over a slot. As in [136](../136-approach/)
keep a fixed reference density 2/9, even at other numbers of marks.
Define μ=2A₁/9, G=(11/5)/√(2A₂/9−μ²). For a binary ring x and real
coefficients a_j use the test velocity

    v(i,z) = G Σ_j a_j [p(z) x_{i+j} − μ].

Shifts are forward in the mark index, modulo n. Do not renormalize v.
Use h=1/16, d=1/40, γ=3/50, g=γd/2 and the
[discrete equation](../115-protect/PLAN.md#the-recurrence)

    u₋₁ = 1−i d(1+g)v,      u₀=1,
    (1+g)uₖ₊₁ = 2uₖ−(1−g)uₖ₋₁ + d²[Δₕuₖ+(1−|uₖ|²)uₖ].

Set D=d(1−g). Then u₁=1+iDv. Averages over all sites, denoted by
brackets, kill the periodic second difference. Thus

    R = Re ⟨u₂⟩ = 1−B ⟨v²⟩,           B = d²D²/(1+g),
    I = Im ⟨u₂⟩ = 2D ⟨v⟩/(1+g)−H ⟨v³⟩,   H = d²D³/(1+g).

This uses the full complex mean. The field at rest, the spatial mean
at tick one and the linearized force alone do not provide this cubic.
Expect zero winding throughout the first two ticks of every test.
Indeed Re u₂=1−B v² pointwise. Below G<9 and the absolute weighted
velocity will be bounded by 40. Check both inequalities and positivity.

## Recover all triples

Suppose n is given and write m=Σ x_i. Denote C(r)=Σ x_i x_{i+r} and
T(p,q)=Σ x_i x_{i+p} x_{i+q}. A single unshifted probe recovers m
because ⟨v²⟩/G²=μ²+(A₂−2μ A₁)m/n and A₂>2μ A₁.

Let X,Y,Z denote the three shifted velocities before multiplying by G,
with offsets 0,p,q. Use v=G(X+bY+cZ) for each b,c=±1. Average the
readings over the four launches, denoting this operation by E. Then

    E[b R]   = −2BG² ⟨XY⟩,      E[c R] = −2BG² ⟨XZ⟩,
    E[bc R]  = −2BG² ⟨YZ⟩,     E[bc I] = −6HG³ ⟨XYZ⟩.

All lower powers drop out of the final combination. The pulse moments
give the following triangular system, including coincident offsets.

    n ⟨XY⟩  = A₂ C(p) − 2μ A₁ m + nμ²,
    n ⟨XYZ⟩ = A₃ T(p,q) − μ A₂ [C(p)+C(q)+C(q−p)] + 3μ² A₁ m − nμ³.

Thus four launches per pair of offsets, plus a common calibration,
recover the ordered triple table. The real part also works at half
filling. Conversely every R,I in this class is a linear combination
of m, pair counts, triple counts and constants. No number of such
readings at tick two breaks an all-triple tie.

## Use fewer launches to predict a turn count

Restrict x here to the family of [148](../148-mixed/). Each group has
marks 0,2,6 or 0,4,6 from its start and the spacings between starts
are 11,…,18. Define

    c_j = T(2,j)−T(j−2,j),        W = c₆ + c₈ + c₉.

By 148, W is the original winding at tick 2,100. This family result
does not say W is permanent on an arbitrary ring.

### Six modified launches

Compare a filter a and its reversed list. These give equal means and
second moments of v because every pair count is independent of direction.
The two launches have equal kinetic energy and equal [initial half-step
energy](../115-protect/PLAN.md#the-recurrence). At k=0 the two gradient
terms cancel and the potential is proportional to ⟨v²⟩. At k=1 the same
calculation applies. The test launches may have different energy from
the original unmodified input.

When subtracting the two cubics, all terms using fewer than three
distinct offsets cancel. Before taking the difference, the contribution
of offsets l<l+p<l+q to ⟨v³⟩ is 6G³ A₃ a_l a_{l+p} a_{l+q} T(p,q)/n
up to pair and lower terms. Put

    K = 6HG³ A₃/n.

If a has unit taps at 0,2,j and is zero elsewhere, the difference I
minus its reflected counterpart is exactly −K c_j. Take the sum for
j=6,8,9. This gives −K W from six measurements.

### Two modified launches

Any ten consecutive slots can contain marked triples only with
successive distances

    (2,4), (2,5), (2,6), (2,7), (4,5)

or their reversals. A triple in one group gives (2,4) or (4,2).
A triple across groups needs a gap of at least five, leaving room
for an internal distance two or four. At distance four only the
intergroup gap five fits. A second following group lies too far away.

Use offsets 0,2,6,8,9 with weights 1,1,1/2,1/2,1/4. The only allowed
triples in this support are (0,2,6), (0,2,8), (0,2,9), (0,6,8) and
(2,6,8). The last two have the reversed orientation. Subtraction leaves
coefficient 1/4 for each of c₆,c₈,c₉, hence a difference of −K W/4.
This uses one launch and its reflected filter on the same input.

### One modified launch

A filter satisfying a_{9−j}=−a_j is its own negative upon reflection.
Thus ⟨v⟩=0 and I changes sign. Define e₉=T(4,9)−T(5,9).
Only spacings 11 contribute to e₉ or c₇. Across such a spacing e₉
counts a forward group on the left minus a reversed group on the
right. The c₇ contribution counts a reversed group on the left minus
a forward group on the right. Therefore e₉=−c₇.

Write the first five coefficients as 1,b,c,d₀,e. Here d₀ is a filter
coefficient independent of the time step. Summing the products across
translated triples gives

    −I/K = k₆ c₆ + (k₇−k₄₅)c₇ + k₈ c₈ + k₉ c₉,
    k₆  = −cd₀(1+b)+(d₀−bc)e,     k₇ = −c²−b²d₀−ce,
    k₈  = −b(c+d₀),               k₉ = −c,      k₄₅ = −e.

These give I=K c W if k₆=k₈=k₉=−c and k₇=k₄₅. Two designs test the
cancellation.

1. Set b=e=1, d₀=0. The last equation requires c²+c=1. In this design
   exactly one positive c works, the reciprocal golden ratio. The
   single group at spacing eleven has W=1 and c₇=−1. Setting c=1
   instead predicts a zero reading there.
2. Set b=2, d₀=−c/2, e=(3c+2)/5. Now k₇−k₄₅=−(8c²−11c−2)/5.
   Choose c=(11−√185)/16. The same turn count follows without the
   golden ratio. Multiplying all filter coefficients by a common
   factor rescales I by its cube and preserves the cancellation.

Thus we can build the golden ratio into one solution by a restriction
on the filter. Neither the wave equation nor the family requires it.
The conversion from I to W assumes n and the signed gain are known.
These formulas reconstruct the previously proved local rule. They
do not derive the later motion from early-time dynamics alone.

## Tests and limits

Use exact arithmetic with G² rational. Divide imaginary amplitudes by
G before calculation. Allow quadratic coefficients for the two odd
filters. Use rational comparisons of squares or enclosing intervals
for rounding. The driver should use the tick recurrence itself. The
checker should use independent geometric counts and expanded moments.
Include controls changing the sign convention or suppressing the force.

1. In `settings.csv` save pulse and gain data, calibration coefficients
   and bounds. In `readout.csv` record counts of tested offset pairs,
   recovered triples and the first differences. Test every ordered p,q
   for each input below, including repeated taps. Require exact match
   of every reconstructed pair and triple count with direct counting.
   Compare the two members of each pair by unshifted readings, all
   pair counts and full T. Predict the first two comparisons always tie.
   Predict that T separates just the middle two pairs.

   * At n=12 use (0,1,3,4,5,8) and (0,3,4,5,7,8) from [134](../134-six/).
   * At n=17 use gaps 3,1,2,2,4,1,4 and 3,1,4,1,2,2,4 from [157](../157-necklaces/).
   * At n=27 use (0,7,8,16,17,19) and (0,1,9,16,17,19) from [142](../142-hidden/).
   * At n=24 use (0,1,2,3,4,5,6,8,10,11,19,21) and (0,1,2,3,4,6,7,8,9,11,17,22).
     These are [96's first pair](../96-triples/README.md#one-example-you-can-check).
     The [different late windings](../142-hidden/) used different launch
     settings than this information test.

2. Save `turns.csv` for the eight single-group launches from [139](../139-contact/trials.csv)
   and the ten launches from [148](../148-mixed/trials.csv). The latter
   comprise eight alternating pairs and A,B on 69 slots at starts
   0,13,27,41,55 with signs +++−− and −−+++ respectively. Use the
   recorded winding after verifying last event tick ≤2,100 and complete
   classification. Expect all four methods (six, two and both single
   designs) to recover it on every row. Check equality of R and mean v
   in each reflected comparison. Verify one unshifted measurement fails
   on A versus B. Check that removing the nonlinear force or reading
   only the real part of a reflected difference gives no contrast.
   Flipping signs on the odd probe should negate I.

3. For the golden design use the actual I, without prior division by
   the gain. Round it to the nearest multiple of 10^(−k) for k=6,7,8
   and divide by Kc. Round again to the nearest integer. Use ties up.
   Predict at least one miss at six places and none at eight. A
   sufficient absolute error tolerance on I is strictly below Kc/2,
   inversely proportional to n. Enclose Kc at n=69, the smallest
   spacing between consecutive integer predictions in these tests.
   Verify nearest-integer success at 99% of this half spacing and failure
   at 101%, both signs. This tests a specific decoder.

4. Outside the family take only the marks 0,4,9 at n=27. Then c₆,c₈,c₉
   and c₇ are all zero but e₉=1. Predict I/K=1 for the golden design
   and zero from the sum of six probes. This isolates why the one-probe
   compression needs the group rule. No claim about the winding of that
   outsider follows.
