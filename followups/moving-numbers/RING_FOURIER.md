# One Fourier frequency isolates the effect of displacement

Experimental · [Affinity test](RING_AFFINITY.md) · [Bounded noise](RING_BLEND.md) · [Verifier](ring_fourier.py) · [Control](ring_fourier_shift.py)

Now let **any** probability law ν on five sites displace each of the three starting positions independently. All three use the same law within a trial. Can a deliberate pattern be guaranteed to beat uniform placement? No. Independent uniform displacement erases every pattern, and the observed data are identical to uniform starts in that case. But a design can preserve information for other laws without paying for it in a particular worst-case bound.

## A preparation closed under this noise

Let Cⱼ=cos(2πj/5). Relative to the heavy at zero, draw the two light offsets (i,j) with probability

    [1 − (Cᵢ+Cⱼ)/2 + r Cᵢ₋ⱼ] / 25.

At clock q=1/2 use r=0.69, and at q=1 use r=0.79. Each term beyond the constant sums to zero. The program checks all 25 probabilities using the cosine values 1, (√5−1)/4 and −(√5+1)/4. Forget the offsets. Observe one terminal weight at the indicated exponential clock.

Each frequency involves the difference of exactly two particle positions. Independent shifts multiply the corresponding complex exponential in expectation by

    h = |Σ νⱼ exp(2πij/5)|²,    0 ≤ h ≤ 1,

where i inside exp denotes the imaginary unit. Therefore the actual preparation is a mixture of the original with weight h and uniform placement with weight 1−h. An arbitrary common translation leaves the pattern unchanged. This is a consequence of the chosen frequency and independence. Correlated errors can act differently on the three pair differences.

## A sharp worst-case moment, not a sharp trial count

Let p,a be the uniform-start histograms for I and A. Use the multiplier M=√(a/p) entrywise. Report A if the product reaches one. Under I bound E M, under A bound E(1/M). Both are the affinity Σ√(pa) at uniform starts. The verifier bounds both strictly below that value at the original design, by rational square root enclosures. Linearity gives the guarantee for every mixture, including changing laws chosen before each independent launch.

For any other launch and positive multiplier, uniform displacement is allowed. At that endpoint Cauchy–Schwarz gives (Σ√(pa))² ≤ (ΣpM)(Σa/M). Hence the larger moment cannot be made smaller than the attained worst case. This establishes optimality only for this maximum of the two moments. The [general bound](RING_AFFINITY.md) gives 58,512,234 and 166,402,598 sufficient trials respectively for 1% errors. If a tighter noise model is justified, the [two-position blend](RING_BLEND.md) gives much stronger guarantees.

The auxiliary calculation convolves five example laws directly and checks the mixture formula numerically to 25 decimal places. The main argument is exact.
