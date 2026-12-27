# 112 · Is the sign change a slice of a fractal?

[108](../108-fronts/PLAN.md) predicts a change in the sign of rule 146 at p+1 equal to a power of two. The argument uses the parity of one binomial coefficient per p. Can we make other coefficients visible **using the same update rule**? Will moving one repeated mark destroy the pattern? What if the local state has three, four or five possible values?

The new tests below start from the written mechanism in 108. They include the original binary example as a boundary case. The number of states and geometry are supplied by the experimenter.

## Change where the two patterns meet

Take r ≥ 1, p = 2r+1, and 0 ≤ h < r. Use [104's general construction](../104-detectors/PLAN.md) with q = ℓ = 3. Both rings have 9p slots. Both contain marks at 0, 2p, 4p. In addition use three consecutive blocks of length p, repeated three times. Within each block the first position is zero and is left free for the shared marks.

* Block W marks all positions 1 through p−1 except odd positions ≥ p−2h.
* Block U marks the odd positions. Block V is empty.
* X repeats W,U,V. Y repeats V,W,U. Thus their extra marks are shifted by p.
* **Perturbation.** For h ≥ 1 move the mark at p−2h−2 in W to p−2h. Do this in every copy of W in both rings. The count of marks stays fixed. There is no such perturbation at h=0.

As in 104, the periodic background and the contribution of each shared mark separately cancel in a sum of identical local measurements. Indeed, 0, 2p and 4p visit the three possible block starts modulo 3p once each. Each single-mark change sees the same three backgrounds in a different order. This also proves equality of all pair counts at any lag by separating shared-shared, periodic-periodic and cross terms.

A window of length 2p+1 can contain two shared marks only at its two endpoints. Those starts are 0 and 2p, omitting p from the three starts above. Subtracting the missing interaction gives the total X minus Y as the interaction of the two endpoints on background W,U minus that on U,V. The endpoint interaction is the output with both present, minus the two outputs with just one present, plus the output with both absent. All shorter window counts agree. These statements also hold after the perturbation.

## A local rule with m states

Use m=2,3,4,5. The input is still binary. At every step synchronously replace a site with neighbors a,c and current value b by

    f(a,b,c) = c−a mod m    if b = 0
             = ac mod m     otherwise.

For m=2 this is exactly rule 146. For the other m this is a chosen extension. After p steps compare the count of each state in X with that in Y. Use **ordinary signed integer differences** for populations, without reducing these counts modulo m.

On U,V the left change is lost at the first update, since f(a,1,0) ignores a. For W,U center the window at coordinate x=0 with endpoints −p,p. In the original case the interior has all ones to the left of d=−2h. Starting at d it alternates 0,1,0,1,… . With the perturbed W the entries at d−2 and d are exchanged.

### Recovering a residue

For the unperturbed word take the moving coordinate z=x−d+t after t updates. For the perturbation use z=x−(d−2)+t instead. In either background, take the endpoints to be one as in the extension of the initial patterns past both ends.

At t=1 the region z < 0 is all ones, nonnegative even positions are zero, and the nonnegative odd positions are all zero except for a single one at z=3 **only in the perturbed case**. This follows from the local rule applied at the boundary. The ones on the left and zeros at nonnegative even z persist. Thus the odd sites z=2j+1 for j ≥ 0 obey

    Aⱼ(t+1) = Aⱼ(t) − Aⱼ₋₁(t) mod m,   A₋₁(t)=1.

The constant boundary supplies (−1)^(j+1) C(t−1,j+1). In the perturbed case the isolated input adds (−1)^(j−1) C(t−1,j−1), treated as zero for j=0. This is Pascal's recurrence with alternating signs.

Put k=r+1+h. Both endpoint effects propagate to the final update along the unique fastest paths of 108. The right path is on odd z, so the next center is zero and it contributes a factor +1. The left path moves through solid ones unchanged, then crosses a zero center exactly k times, or k+1 after the perturbation. Each crossing contributes −1. The final center before the last update is also zero. Consequently if a,c are the initial left and right endpoints, the measured state is

    A + α(a−1) + c−1 mod m.

Here α=(−1)^k in the original and α=(−1)^(k+1) after the move. Evaluating the odd-site formula at t=p gives

    original      αA = C(2r,k)                           mod m
    perturbed     αA = C(2r,k−1) + C(2r,k+1)            mod m.

For a unit vector e indexed cyclically by states, the whole population difference vector should be

    e_A − e_(A−α) − e_(A−1) + e_(A−α−1).

This predicts the vector from the geometry. It also works in reverse. For m ≥ 3, a −2 entry locates A−1 and means α=1. A +2 entry locates A and means α=−1. For m=2 the +2 entry locates A, and both signs of α represent one modulo two. Thus the counts alone determine the residue αA. A recovered zero is still a distinction between the two rings.

**One-row shift.** The original entry at (r+1,h) equals C(2r+2,k+1). By applying Pascal's identity twice this exceeds the perturbed expression at (r,h) by 2C(2r,k) before reduction. Predict the measured residues coincide for every binary perturbation. Test and expect failures of the same equality at each larger m. At r=2,h=1 the integer difference is already 2.

## Counting the nonzero cells

Write u=r−1−h, so the original coefficient is also C(2r,u) with 0 ≤ u < r. Our experiment reads the strict left half of every even row of Pascal's triangle. The familiar digit structure follows for prime m by expanding (1+x)^n modulo m one base-m digit at a time, using (1+x)^m = 1+x^m modulo m. Each coefficient is the product of the corresponding digit coefficients. For background see [Rowland on nonzero binomial coefficients modulo prime powers](https://ericrowland.github.io/papers/The_number_of_nonzero_binomial_coefficients_modulo_p%5Ealpha.pdf).

* **Two states.** In row 2r there are 2 raised to the number of one bits in r nonzero entries. For r > 0 the center is even and the halves are symmetric. Summing over r=1,…,2^j−1 predicts (3^j−1)/2 nonzero cells. This is the Sierpiński pattern in a restricted set of rows and columns. Odd u positions are always zero.
* **Three or five states.** For odd prime m count even rows n=2r < m^j. The number of nonzero entries in a row is the product of one plus each digit. The sum over all rows is B^j with B=m(m+1)/2. Giving each row the sign (−1)^n instead gives C^j with C=(m+1)/2, since the parity of n equals the parity of its digit sum. Thus the even rows contain (B^j+C^j)/2 entries. There are C^j nonzero centers, since adding r to itself must have no base-m carries. Subtract the centers and halve. Predict (B^j−C^j)/4 nonzero measured cells.
* **Four states.** Challenge the digit-product formula in base four. It predicts zero at r=6,h=3, yet C(12,2) = 66 leaves 2. Instead count expansions 2r=u+v in binary with at most one carry. This test follows from the exponent of 2 in n! being n minus its count of one bits, by summing floor(n/2^a) for a ≥ 1. The exponent in C(2r,u) is the number of carries. Through r=2^j−1 the lowest sum bit must be zero and the last addition must have no outgoing carry. With no carries there are 3^j choices of (u,v) including order. One carry at bit zero leaves 3^(j−1) choices. A single carry starting at any of the next j−1 bits contributes 3^(j−2) choices per starting bit, since it must stop immediately. There are j+1 eligible centers u=v, from r=0 and the j powers of two. For j ≥ 2 predict

      [3^j + 3^(j−1) + (j−1)3^(j−2) − j − 1]/2

  nonzero entries. For j=1 predict one.

## Frozen tests

1. In `cells.csv` measure every local comparison at 1 ≤ r ≤ 127 for all four state counts and both mask designs whenever defined. Retain the population difference vector, decoded residue, binomial prediction, next-row prediction and the digit-product control. Check signs and residues exactly. One mismatch rejects the corresponding identity.
2. In `totals.csv` compare every complete scale above, through j=7 for m=2,4, through j=5 for m=3 and through j=3 for m=5. Also give totals over all 127 rows. Check how many shifted observations change their original residue and how many match the next row. At r=127 the next-row value is a mathematical prediction outside the measured range. Report that separately from within-range matches.
3. In `rings.csv` evolve both full periodic rings for r = 1 through 12, 15,16,17,31,32,33,63,64. Use distinct h in {0, floor((r−1)/2), r−1}, both variants when defined and all four state counts. Check pair counts, populations at every earlier update, the first differing update and the final difference vector. The checker uses an independent implementation of the local gate and mask construction.

The full-ring tests include fresh alignments and the old h=0 binary case. The predictions specify a particular lattice rule with externally chosen states. No inference about prime detection by a physical wave, or the growth of plants, follows from a repeating triangular pattern here.
