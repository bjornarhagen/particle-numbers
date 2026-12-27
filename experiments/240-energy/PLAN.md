# 240 · How much energy must a phase reference add?

Use [234's five-image design](../234-reference/#a-lower-cost-with-five-images)
on the free ring. We predict a fourfold cut in added energy
at the same allowed camera error. A smaller error of order
1/P² should suffice for bounded added energy even as the
number P of angles mixed by free evolution increases. We
will also try to break the reconstruction by canceling a
single recovered product exactly.

## Two shifts of a phase pattern

Assume exactly the regularity, timing and alignment of 234.
The initial density I=|u|² has mean one and lies in [ρ,B]
with ρ>0. Write κ for an upper bound on the initial mean
of |u′|² and R=κ/ρ. Use

    P≥2,      R<ceil(P/2)²,      N=PL≥256R,

where L is a positive multiple of four. Let τ=π/P, δ=2π/P
and Δ=2π/N. Each reading averages a whole bin **uniformly**
and has an independent absolute error ≤ε.

Use one unchanged preparation. On each of two arcs of width
δ, starting separately at 0 and δ/2, apply phases ±β to two
more copies. Each β rises from zero to α over the first
quarter arc, stays at α over the middle half and falls to
zero over the last quarter. Use the cubic 3s²−2s³ for the
fractional change over either transition. Take 0<α≤2π/3.

For 0≤x<δ consider the inputs at x+kδ and outputs at
x+π+jδ. At 0≤x<δ/4 select the second pattern and reference
k=1. At δ/4≤x<3δ/4 select the first and k=0. Otherwise
select the second and k=0. Relabel inputs and outputs
cyclically from the reference. Each whole bin in x uses
one pattern on its plateau, so there is no transition error.

## Keep the exact noise cost

At each output j write the complex wave as A_j exp(iq)+B_j
where q=0,α,−α is the phase change on the reference term.
Let Y₀,Y₊,Y₋ be the corresponding densities. The cross term
S_j=A_j conj(B_j) equals

    (2Y₀−Y₊−Y₋)/[4(1−cos α)] + i(Y₋−Y₊)/(4 sin α).

Set h=1−cos α. The maximum error in S_j is ε/h.
The norm is convex in the three errors, so test the eight
corners. Equal errors in the two modified images give at
most ε/h, attained with opposite error in the unchanged
image. Opposite errors in the modified images give
ε/[2h cos(α/2)], at most ε/h in this range.

As in [234](../234-reference/PLAN.md#read-every-phase-relative-to-one-site),
for C_k=exp(iπk−iπk²/P) form

    Z_k = conj(C_k) Σ_j S_j exp(−i jkδ),        1≤k<P.

This returns the bin mean of u₀ conj(u_k), with additive
error at most Pε/h. We predict success whenever

    ε ≤ 3ρ h/(8P).                                      (1)

At 60° this equals the previous five-image allowance
3ρ/(16P). The new argument uses uniform averaging and
does not cover arbitrary weights inside each bin.

## Spend the kinetic bound once across both half bins

Put χ=2π√(R/N)≤π/8. For a fixed pair of inputs let
K₊ and K₋ be the fractions of the total kinetic budget
2πκ in the two right and two left half bins respectively.
They sum to at most one since these intervals are disjoint.
For κ=0 the field is constant and take K₊=K₋=0.

At distance tΔ/2 from each center on the same side, write
the two fields as their central values times 1+d₀,1+d_k.
Cauchy–Schwarz over the two paths of combined length tΔ
gives

    D=|d₀|+|d_k| ≤ √(tΔ · 2πκ K_± / ρ) = χ√(t K_±).

The relative complex change of their product with conjugation
is at most D+D²/4. Integrate for 0≤t≤1 on each side and
average. The relative change of the bin mean from the
central product is at most

    χ(√K₊+√K₋)/3 + χ²(K₊+K₋)/16 ≤ √2 χ/3 + χ²/16 < 1/5.

Use π<22/7 and √2<10/7. Under (1) the total relative complex
error is below 1/5+3/8=23/40 < sin(π/5), since the central
product has magnitude at least ρ. Thus its phase error is
below π/5. With normalized relative phases v₀=1,
v_k=conj(Z_k)/|Z_k|, form the links v_{k+1} conj(v_k).
Undo the cyclic relabeling before following the links around
the ring. The change between successive true phase increments
is at most √2 χ as shown in 234. Since

    √2 χ + 4π/5 < π,

the [same lifting argument](../234-reference/PLAN.md#lift-the-phase-differences-without-rounding-each-one)
recovers W uniquely. It uses one common choice of full turns
for all the links. The individual errors cancel around each
P-point group even when the reference changes between groups.

## Energy and an exact failure

The peak slope and mean squared slope of either pattern are

    S = 3Pα/π,        E = 12P α²/(5π²).

By 234 the mean added energy of each opposite pair lies
between ρE and BE. Thus halving α from 120° to 60° quarters
both E and the actual added energy at fixed input. For
h=1/(2P), α=2 arcsin(1/(2√P)), the allowed noise is
3ρ/(16P²). Since sin y≤y and sin y≥3y/π for 0≤y≤π/6,

    12/(5π²) ≤ E ≤ 4/15,        E → 12/(5π²).

Peak slope still grows like √P. Bounded added energy here
assumes B bounded as well.

Now take P divisible by four and uniform u=1. For k=P/2,
C_k=(−1)^(P/4). At any one bin group, after relabeling, set
the unchanged image errors to −C_k(−1)^j ε and both modified
image errors to their negatives. This subtracts Pε/h from
Z_k=1. At ε=h/P the normalization is undefined. Thus a
guarantee for this direct construction on all allowed errors
requires ε<h/P≤α²/(2P), hence

    E > 24 P² ε/(5π²).

For fixed ρ the sufficient noise and this failure scale the
same way in P and h. This is a failure of the specified
decoder, which normalizes every recovered product. We do
not assert ambiguity of all five noisy images or optimality
among possible masks.

## Tests before scoring

Use two independent standard Python implementations
`energy.py` and `check.py`. Inputs are specified here.

1. In `designs.csv` use P=4,7,8,9,13,16,32,64,128,256,1024.
   Test 120°, 60° and h=1/(2P), with ρ=1 for the noise
   thresholds. Record h, S, E, (1), ε=h/P and whether the
   stated cancellation applies. Verify the energy and
   angular inequalities, the eight error corners and the
   fourfold saving. For the shrinking angles expect E
   strictly decreasing on this grid and within 1% of its
   limit from P=16 onward. Test the 1% threshold also at
   P=7, expecting failure there. Check cancellation exactly
   and at 99% of its threshold for every applicable row.
2. In `controls.csv` test all three angle choices with
   the following pure waves, z=exp(iθ).

   | Wave | ρ | κ | P | L | W |
   | --- | ---: | ---: | ---: | ---: | ---: |
   | z³ | 1 | 9 | 8 | 288 | 3 |
   | A of 201 | 8/25 | 173/25 | 9 | 616 | −3 |
   | B of 201 | 8/25 | 77/25 | 7 | 352 | 1 |
   | z⁻²(2+i z²)/√5 | 1/5 | 16/5 | 9 | 456 | −2 |

   A and B use amplitudes (6,3,2,1) and (2,1,6,3) on
   −3,−1,1,3, each divided by √50. At every bin group
   r=0,…,L−1 compute the three selected density means by
   integrating all mode pairs with their exact bin factors
   sinc((m−n)Δ/2), with sinc(0)=1. The two unused images
   at that bin do not enter the estimate. Independently
   integrate the reference products directly, adding the
   Fourier-transformed noise. Use floating arithmetic for
   the finite sums.
3. At the allowance (1) use sign + if
   ((j+1)(r+1)+3s+js) mod 7 < 3, otherwise −, with j
   the output index after relabeling and s=0,1,2 for
   unchanged, positive and negative images. Require every
   relative phase error below π/5, every group sum in turns
   within 10⁻⁸ of an integer and every reconstructed W
   correct. Test omitting the cyclic restoration as a
   diagnostic and record any misses without predicting
   their number. Compare peak relative errors and phase
   errors to six decimals and S,E to six decimals. Use
   rational arithmetic for the thresholds and the signed
   cancellation. A missed prediction withdraws that test.
   A failure in the bin, noise or lifting bounds withdraws
   the dependent guarantee.
