# 162 · Read two widths together to count the triples

[157](../157-necklaces/) gives pairs of different rings with identical
single-time histograms at every width. A product of readings at two
widths can break some ties. Can it always recover all triples? These
predictions and finite differences precede the new tests.

## The measurement

Let x be a binary ring of length n≥6. Use one fixed weight r>0 and
the registers of [145](../145-labels/). At each site i set

    hᵢ(s) = Σ_{0≤j<s} r^j x_{i−j},      hᵢ(0)=0.

Keep the following numbers, pairing the readings at the **same** site
before summing over sites. Only the indicated triangle is available.

    Y(s,t) = Σ_i hᵢ(s)² hᵢ(t),    1≤t≤s≤K,    K=floor(2n/3).

Write P_s=Y(s,s), P_0=Y(s,0)=0. Let

    C(s)   = Σ_i x_i x_{i−s},
    T(s,t) = Σ_i x_i x_{i−s} x_{i−t}.

Include repeated taps. Thus T(s,s)=T(s,0)=C(s) and C(0)=P₁ is the
number of marks m. Predict that Y determines the whole T table at
**every** r>0. Conversely T determines every mixed reading at every r
by expanding the three factors. No such reading can break the all-triple
ambiguities of [134](../134-six/).

## How to isolate one triple

Extend the shorter register by one tap. Subtract its old reading.

    D(s,t) = Y(s,t+1)−Y(s,t) = r^t Σ_i hᵢ(s)² x_{i−t}.

Now D(s+1,t)−D(s,t) retains only ordered pairs in the squared register
using the tap at delay s. Remove the pairs that omit delay zero by
subtracting the same difference shifted by one tap. Each of the three
factors then has one additional power of r. Thus, for 0<t<s<K,

    D(s+1,t)−D(s,t)−r³ [D(s,t−1)−D(s−1,t−1)]
        = 2 r^(s+t) T(s,t).

The two survivors put delays 0,s in the first two factors in either
order. All four D's use only the available triangle. At r=1 the two
contributions of Y(s,t) cancel. Only six readings are needed for an
interior triple, or four if t=1.

For pair counts use the [ordinary endpoint subtraction](../140-blind/PLAN.md#rearrange-three-gaps)
for 1≤s<K.

    L_s = P_{s+1}−(1+r³)P_s+r³P_{s−1}
        = 3r^s(1+r^s) C(s) + 6r^s Σ_{0<t<s} r^t T(s,t).

This recovers all marked triples and pairs inside K consecutive sites.
The [remaining entries](../129-recovery/PLAN.md#what-hₖ-already-determines)
follow by subtracting the visible triples from the known marginal
Σ_{z≠0,a} T(a,z)=(m−2)C(a) and using cyclic symmetry of the tap gaps.

This width is sharp for recovering T. Use the [three-mark examples](../129-recovery/PLAN.md#lower-bound-with-three-marks)
with gaps a<b<c. Their reflections agree on all word counts through
width K−1. At width K=a+b+1 one orientation has the interior tap at a
and the other at b, giving different T. At r=1 reflection preserves
every ordinary power of each single window sum, at every width.
The final scalar window alone can miss the order even when every mixed
reading is recoverable.

A prime length gives identification up to rotation. For a nonconstant
binary ring of prime length every Fourier coefficient is nonzero.
Indeed a polynomial with rational coefficients of degree at most n−1
vanishing at a primitive nth root must be a multiple of 1+z+…+z^(n−1).
For prime n its irreducibility follows by substituting z+1 and applying
Eisenstein's criterion at n. The zero frequency is the number of marks.
The [Fourier formula](../129-recovery/PLAN.md#a-shared-word-limits-the-number-of-missing-frequencies)
for T then forces the ratio of two signals' Fourier coefficients to
have modulus one and multiply under addition of the frequencies.
It is a character, giving only a shift of the ring. The constant rings
are identified by the number of marks.

## What if the readings are rounded?

Take r=1. Every register now contains a count of marks. The six-term
formula alone recovers a single T by rounding if every **raw** reading
has absolute error less than 1/6. Aligning all six errors with the
coefficient signs gives an error of exactly half a unit at that boundary.
When integer raw measurements are expected, one can simply round the
entries first if their individual errors are below 1/2.

For a comparison to [137](../137-optimum/) measure the **normalized**
quantities Y(s,t)/(n s² t) instead. Predict that a uniform error strictly
below

    ε = 1/[n K² (K−1)]

suffices to reconstruct the whole T table. This is a sufficient bound.
It need not be sharp for a particular n.

1. Undo the normalization. The raw errors are strictly below
   s²t/[K²(K−1)]. At t=1 this is at most 1/(K−1)≤1/3. Round to the
   nearest integer to recover the first column and in particular m.
2. Since q³−q is divisible by six at integer q, P_s≡s m modulo six.
   Its raw error is below K/(K−1)≤4/3. Choose the nearest integer
   in that residue class.
3. Independently of the missing readings,

       Y(s+1,1)−Y(s,1) = 3 C(s) + 2 Σ_{0<t<s} T(s,t).

   Subtract L_s/3 to obtain C(s). This determines all needed pairs.
4. For t<s the raw error is below one. Since q²≡q modulo two,

       Y(s,t) ≡ Σ_{0≤i<s, 0≤j<t} C(i−j)   modulo two.

   Choose the nearest integer of the known parity and apply the
   finite differences to the exact triangle.

## Tests and controls

Use exact integer or rational arithmetic. Save `triples.csv` and `noise.csv`.
Only cases specified for β use the algebraic retention β²+β³=1 in (0,1).

1. On every binary rotation class of length 6 through 13 test r=1, 1/2
   and 2. Reconstruct T from Y and compare with direct counts at every
   ordered lag, including the hidden entries. Predict that all pairs
   having equal Y coincide exactly with those having equal T. Check the
   three-mark lower bound for n=6 through 60 at r=1. Test both directions
   against the single-width cubic and the paired triangle.
2. At β compare the two orientations of the 17-slot and both 137-slot
   examples from [157](../157-necklaces/). Verify exact diagonal equality.
   Require a mixed distinction in each example and reconstruct T through
   K, including all lags by completion. The two examples at 137 should
   first differ at width seven in the long-run case and strictly later
   in the separated case. Use arithmetic in 1,β,β² or a direct check of
   the polynomial identity and the first separating coefficient. Repeat
   with r=1. Use the 12- and 24-slot structural ties from [134](../134-six/)
   as controls predicting no mixed separation.

   At r=1 the two orientations have identical entire count histograms.
   The label proof of 157 matches the distance distributions for every
   fixed number j of successive gaps. For j≥1, each run of j gaps of
   distance d<t fits in t−d length-t windows. A window with q marks
   contains max(q−j,0) such runs. The sums of these counts over windows,
   together with the sum of q and the number of windows, determine the
   histogram by taking second differences in j.
3. On all 10,966 six-mark rotation classes at n=27, use r=1. Round the
   171 normalized entries to three, four and five decimal places by
   nearest integer after scaling, ties up. Count unordered collisions.
   We predict at least one at four places and none at five. Verify the
   exact decoding of all entries at five places, including the controls
   on each integer residue class. This uses more observations than the
   eighteen diagonal readings of 137. For a sharp test of a local formula
   align absolute raw errors 1/6 on the six entries for s=3,t=2 and
   verify the half-unit displacement. For the general tolerance, perturb
   each entry of the 27-slot [126 row eleven](../126-gaps/PLAN.md#the-finite-classification)
   with label values four and five at 99/100 of ε, both signs, and check
   exact recovery. Report what fails when perturbing the off-diagonal
   entry s=18,t=17 by 101/100 of ε instead. A failure of this decoder
   does not prove that every decoder fails.
