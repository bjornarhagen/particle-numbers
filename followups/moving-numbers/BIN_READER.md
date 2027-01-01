# One vertical frequency and a finite array of horizontal bins

Experimental · [Grid profile](GRID_RANGE.md) · [Repeated cancellations](BINOMIAL_RANGE.md) · [Factor test](bin_reader.py) · [Controls](bin_checks.py) · [Noise cost](BIN_NOISE.md)

**Below half the stock width, a finite instrument can recover the hidden second input without measuring high powers of the vertical coordinate.** It needs one bound on mean absolute height, or a preliminary measurement of that quantity. It uses at most 2n complex numbers for a stock spanning n grid gaps. Count each complex number as two real readings.

## The preparation and the measurements

Use X=x₀+jh with the positive endpoint weights of the [grid model](GRID_RANGE.md) and known polynomial P(z)=Σ pⱼzʲ. Write u=X+S, v=Y+bu, with X independent of (S,Y), |S|≤R<nh/2 and finite mean absolute Y. This observation even tolerates unknown vertical bias.

Choose a positive frequency t as described below. Make bins k=floor((u−x₀+R)/h) and record the means Hₖ of exp(itv) restricted to each bin, normalized by total packet mass. Every sample contributes one sine and one cosine at the same frequency. Form

    H(z)=Σ Hₖ zᵏ = P(exp(itbh) z) Q(z),
    Q(z)=mean exp(it[Y+b(x₀+S)]) z^floor((S+R)/h).

This follows by conditioning on j. The bin index is j plus a number from zero through n−1. Thus H has degree at most 2n−1. A continuous version averages over small common displacements of the bin origin. Start the first bin a little farther left so that all the displaced choices retain these same index bounds. The strict width inequality provides room. Each displaced rule has the same first factor.

## Choose a frequency that cannot lose the signal

Let M be a finite upper bound on mean |v|. If measured zero, b=0 because conditioning on (S,Y) and keeping the two endpoints gives

    M ≥ min(p₀,pₙ) nh |b|.

Take α to be the least positive rotation angle taking some root of P to a root of P, allowing the same root after 2π. Since P has finitely many nonzero roots, α>0. Choose t so tM≤1/4 and tM/[n min(p₀,pₙ)]≤α/4. Then |H(1)|≥3/4 by |exp(ix)−1|≤|x|. Two different admissible b values rotate P by angles differing by less than α. The resulting degree-n factors have disjoint root sets. Their product cannot divide a nonzero polynomial of degree below 2n. This proves unique recovery. Finding the factor is additional work at the observer.

For [n fair steps](BINOMIAL_RANGE.md), M≥|b|/2 by conditioning on one step. Use h=1 and t=1/(4M) when M>0. The only root of multiplicity at least n is −exp(−itb). The phase of its negative gives −tb without wrapping. A bound known in advance makes all measurements fixed. Measuring M first makes this a two-pass observer.

## Limits and checks

The check compares 350 generated products with the known polynomial factor, including 50 direct recoveries from four complex bins at n=2. The second implementation compares non-binomial profiles. Taking t=π/2 with independent equal heights ±1 and zero shift erases all bin means for both b=−1 and b=1. Taking t very small makes distinct phase shifts hard to separate. The [two-step error test](BIN_NOISE.md) quantifies that issue.

This uses identical calibrated grid spacing, independence, bounded shifts and exact means. A bin label may move under a small position error. The exact repeated-root formula in the code is a check on well-behaved samples and should not be used as a general noisy decoder. A full measurement of the original hidden coordinates or their history is unnecessary in the stated range.
