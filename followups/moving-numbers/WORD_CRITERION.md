# When does a pair of letters preserve every word?

Experimental criterion · [Four-species structure](THREE_READINGS.md) · [All short slopes](word_criterion.py) · [Packet test](all_letters.py) · [Identity sweep](IDENTITY_SWEEP.md)

**In the associative four-species model, two distinct letters with identical arithmetic readings retain every word exactly when the two signed readings are both nonzero and differ in absolute value.** Either letter may itself be a packet.

Use a unital noncommutative table with nonnegative integer coefficients and one-step mixing from both sides. Take distinct nonnegative integer packets L,R agreeing under all three scalar readings. Put p=u(L)=u(R), q=v(L)=v(R), with u,v the two readings on the diagonal of the [triangular component](THREE_READINGS.md). These are integers. Since all coordinates together distinguish L from R, their h entries differ.

## Proof

The difference between the h coordinates of two words of the same length n is h(L)−h(R) times a sum

    Σ from j=1 to n of eⱼ pʲ⁻¹ qⁿ⁻ʲ,    eⱼ in {−1,0,1}.

This follows by expanding the triangular product once for each position. An eⱼ is nonzero exactly where the letters differ. If p or q vanishes at least one position is lost already at length two. If |p|=|q|≠0, there are at most n+1 different sums of the two letter contributions after allowing for sign flips, so collisions occur.

Otherwise divide a hypothetical zero sum by qⁿ⁻¹. The rational number p/q would be a root of a nonzero polynomial with coefficients −1,0,1. Remove powers of the variable. Its first and last coefficients now have absolute value one. A reduced rational root must have numerator and denominator dividing those coefficients, so can only be 1 or −1. Both were excluded. Thus every word of the given length survives. At least one of |p| and |q| is two or larger. Its absolute scalar value raised to the word length also distinguishes different lengths.

The proof uses integrality. For real yields a ratio could be an irrational root of one of those polynomials. The result also requires all three scalar readings to agree on the two initial letters. It is a statement about exact accessibility of distinct packets, not a noise margin.

The abstract test checks all 169 signed integer pairs between −6 and 6 through length ten. The direct packet check groups every vector of four counts from zero through three by its three readings on the binary table. Of 224 eligible pairs, 92 retain all 64 length-six words. The criterion agrees on every pair. The [identity sweep](IDENTITY_SWEEP.md) illustrates how one can cross the boundary by preparation alone.
