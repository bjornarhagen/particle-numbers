# Where can the extra spacing come from?

Experimental preparation · [Error budget](NOISY_RECEIPT.md) · [Fixed translations](PREPARE_LENGTH.md) · [Verifier](spaced_writer.py) · [Control](spaced_letters.py)

**A fixed translation can shift a block. It cannot spread that block out.** The additional step can be supplied either by separating stock or by preparing directly from the letters. The two routes agree on every output count.

At length n put K=2ⁿ, T=A+B, ℓ=(T−K+1)/2 and s=2^(L+1)−2^(n+1). The original packet has A=ℓ+z. The target has A=g(s+z).

## From an assembled packet

Set aside ℓ particles of each label. This leaves K−1 variable particles. Give each one g−1 companions of its own type by relabeling particles from the stock. Assign gs of the remaining stock to A and all others to B. The capacity bound ensures these amounts exist. The total and all three arithmetic readings stay fixed when the stock is included. The operation requires sorting, counting, matching and relabeling. It can be done without solving for the word.

Ordinary positive circuits with fixed constants, sums, products and fixed A/B translations or exchanges cannot do this scaling for g>1 on the whole grade. Their positive reading is a polynomial with nonnegative integer coefficients in w=6ⁿ. A signal-dependent output must keep a copy of the signal unless all its paths are multiplied by zero. With w>1 a polynomial containing a signal term and equal to w can only be the single monomial w. Thus the surviving branch passes through units and fixed split shifts or reversals, which cannot increase the magnitude of differences. This bound excludes operations such as separating a stock.

## From individual letters

Orient even positions by swapping A and B. Supply g·2^(n−j) copies of the oriented letter at position j starting at one. Add the original I and C counts, gs copies of A and T−g(s+K−1) copies of B. This uses a positional schedule. It encodes the alternating binary index directly. The verifier and control compare this preparation with actual table products.

## Multiplication afterward

For h=A−B the new hidden value is g h+βₙ where

    βₙ=g(2s+2ⁿ−1)−T.

The [ordinary multiplication law](PRODUCT_CONFLICT.md) still applies. After composing lengths i,j, translate A by

    (βᵢ₊ⱼ − (−1)^i βⱼ − 2^j βᵢ) / 2

and B oppositely. This is an integer because both splits have the same total and the desired hidden difference has that parity. The correction uses only the lengths and settings. For 11+11, L=22 and g=3 it moves 4,700,800,103,449,603 particles from A to B. The code has a short formula and a large physical cost.
