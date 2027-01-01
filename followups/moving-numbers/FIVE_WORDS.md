# Five integer coefficients in one outgoing wave

Experimental · [Mixed response](RELATIVE_SERIES.md) · [Exact design](five_words.py) · [Signed controls](five_check.py) · [Three-coefficient comparison](TRIPLES.md)

**Two independent senders can encode five signed integers each. Five point readings after one interaction suffice to recover five coefficients of their polynomial product.** This statement is about the full continuum model with specified preparations, locations and coupling. The calibration below is deliberately conservative. Even at capacity one it asks for absolute errors below 10⁻¹⁴³. It provides an existence proof with a severe cost.

For example, when both senders choose (0,0,1,0,0), the result is (0,0,0,0,1). The three-coefficient arithmetic would discard the last two entries. For (2,−1,0,3,−2) and (3,4,0,0,1) the result is (6,5,−4,9,8).

## Preselect the encoding

Use the same [two-stage equations](TRAVELLING.md), quartic carrier φ and independent unit slots as for [triples](TRIPLES.md). Let u=1/2−z on the first slot, u=y−5/2 on the second. For integer capacity N≥1 choose

    C=2000000,    ε=1/(10¹² N),    λ=ε²/16,    α=ε².

Define the five by five matrix Hᵢⱼ=∫ φ(u+1/2) u^(i+j) du / i! on [−1/2,1/2] with indices from zero. Before the row scaling by 1/i! it is positive definite, since every nonzero polynomial has strictly positive weighted square integral. For a sender's own word a use

    g = φ(u+1/2) Σⱼ (H⁻¹a)ⱼ uʲ / (CN).

Launch αg, and likewise αh on the second slot using its own word b. No sender is given the other word. Let bⱼ here denote the absolute row sums of H⁻¹ for the following bound only. Put A=Σ bⱼ/2ʲ and B=Σ j bⱼ/2^(j−1) for j≥1 in the second sum. Since |φ′|≤4, the required divisor for |g|≤1, |g′|≤5 is at most max(A,(4A+B)/5)=60729669/32<C. The same bound applies to h.

The first five divided moments in u are exactly the word divided by CN. The actual separation is 2+u₁+u₂. Thus D₀,…,D₄ for g,h are the coefficients of exp(2t)a(t)b(t)/(CN)² through degree four. The shift by two is independent of either word.

## A single measurement

Sample p₂ at t=2, x=2−s with the original five positions s=3/12,6/12,9/12,10/12,12/12. Let F be the primitive of φ. Invert the matrix of values of these shapes, in order,

    φ,    −F³/6,    φ F²/2,    −F⁵/120,    φ F⁴/24.

Apply this inverse to the five measurements. Divide each coordinate k by α² λ^(1+ceil(k/2)). Multiply the resulting polynomial by (CN)² exp(−2t), retaining degrees zero through four. Round each coefficient once. The whole operation before rounding is one fixed linear map.

The [mixed-response formula](RELATIVE_SERIES.md) gives the desired product exactly on the retained terms. The [checks](five_check.py) directly construct the launches, integrate, sample and reconstruct all 25 basis products and three signed controls. They use exact fractions on the retained part. The following argument covers the rest of the actual dynamics.

## Why all higher terms remain small

The [absolute series calculation](SENDER_GAP.md) gives a uniform sum below 0.53 at unit coupling and unit sender strengths for these envelopes. Each positive update uses sums, integration and products before cancellation. Tracking separate powers of the two input amplitudes and adding at one yields the same bound. No numerical truncation of the evolution is assumed.

The signal vanishes if either multiplier is absent. Reversing only g reverses the first multiplier and both detectors. Reversing only h reverses that multiplier and the last detector. Thus p₂ is odd in each sender amplitude separately. All terms outside the mixed derivative carry at least α⁴. They start at ε⁴, since the whole ε² signal is bilinear. Their sum is bounded by 0.53 α⁴ ε⁴. The mixed terms beyond the five shapes start at ε⁸, costing at most 0.53 α² ε⁸. Together this is ≤1.06 ε¹².

After factoring out (CN)²/(α² λ³), the largest absolute row sum is below 670000. The exact program checks the inverse and sums its row norms against the absolute coefficients of exp(−2t), using λ≤1. Therefore the total gain is below 1.098 × 10¹⁴² N¹². The discarded signal contributes less than 0.012 in any answer. Extra errors of 10⁻¹⁴³/N¹² per sample give combined error below 0.125.

## Any prescribed finite length

For odd length 2r+1 repeat the positive definite moment construction through degree 2r. Increase C as needed to meet the same envelopes. The shapes have distinct lowest powers at the origin, so some 2r+1 points give an invertible evaluation matrix. Otherwise every evaluation row would lie in a proper subspace and a nonzero linear combination of shapes would vanish everywhere.

For r≥1 use α=εʳ. The receiver norm grows at most as a length-dependent constant times N² ε^(−4r−2). The mixed remainder costs at most 0.53 α² ε^(2r+4). The other terms cost at most 0.53 α⁴ ε⁴. Both give decoded errors bounded by a constant times N² ε². Thus sufficiently small positive ε for each length and capacity gives a nonzero noise margin. Pad shorter words with zeros and discard surplus outputs.

This is a family of finite calibrations. It does not give a single device reading an infinite sequence with positive precision. Nor does it show automatic reuse of the wave as a new operand. Even for five entries, a conventional polynomial product is vastly easier to evaluate.
