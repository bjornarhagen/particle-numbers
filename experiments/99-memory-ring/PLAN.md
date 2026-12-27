# 99 · Can a one-way memory distinguish rings?

[97](../97-bispectrum/) measured two Fourier components of an entire mask. Here each slot reads just its neighbor and its own input. Keep the direction around the ring. Ask what a single average of the **cube** of this memory can distinguish. The averaging and the readout time are supplied by us.

## Device and controls

Hold the binary mask x fixed. Start every memory at zero and update all slots together.

    yᵢ(t+1) = xᵢ + ρ yᵢ₋₁(t)       0 < ρ < 1
    U(t) = 1 + ρ + … + ρ^(t−1)
    zᵢ(t) = yᵢ(t)/U(t)

After t ticks the signal covers t slots including its own. At t = n it covers the ring once. Every later complete lap gives exactly the same z, which also equals the normalized steady state. This filter stores previous inputs. It need not be a good way to compress them.

* Use the mean of z³ as the primary reading. Also take the mean of (2z−1)³ for inputs coded ±1 and the mean of (z−m)³ where m is the mask's mean. The latter requires knowing the mean. Include the mean of z² as a pair-only control. The mean of z itself always equals m.
* Use max z around the ring as a control for simply storing the word. At ρ = 1/2 each slot holds its entire rotated binary word divided by 2ⁿ−1. Taking the maximum forgets only the starting slot. In fact every rational ρ strictly between 0 and 1 gives distinct local words. A nonzero difference polynomial with leading coefficient ±1 cannot have such a rational root. At ρ = 1/e the leading difference dominates the tail because ρ < 1/2. At the inverse golden ratio g = (√5−1)/2, a 1 can be replaced locally by two successive 1s one and two steps later since 1 = g + g². Check the maximum on the actual rings.
* Test the four moments after one lap at 1/e, 1/3, 1/2, 3/5, 5/8, 2/3, g, g−0.001 and g+0.001. The last two controls preserve the degree of the algebraic number. For the maximum use 1/e, 1/2 and g. Test the raw cube at every shorter length at 1/e. Repeat on all nonconstant rotation classes and the subset with exactly floor(n/2) marks, n = 3 through 19. Use the classes and uniform weighting convention of 97. Reflections count separately unless they are rotations.

## Why this might work

For any rational input b define the integer or rational polynomial

    P(ρ) = Σᵢ ( Σ_{j=0}^{n−1} bᵢ₋ⱼ ρʲ )³.

The coefficient at degree d sums triple counts over delays with total d, so distinct triple portraits can in principle be merged. The normalized mean is P/(n U³). At ρ = 1/e equality is equivalent to identical polynomials by the [transcendence of e](https://web.math.utk.edu/~afreire/m400su06/transcendence%20of%20e.pdf). In particular, coefficient equality at this one gain determines the whole rational function below.

Write H = P/[n(1−ρⁿ)³] for the steady **unnormalized** cubic mean. With F as in 97 and ω = exp(−2πi/n), the geometric sum gives

    H(ρ) = Σ_{k+l+m=0 mod n} F(k)F(l)F(m) /
            [(1−ρωᵏ)(1−ρωˡ)(1−ρωᵐ)].

Take the limit at ρ = ω^(−1) after multiplying by (1−ρω)². For n > 3 the surviving terms are the three permutations of (1,1,−2), giving 3 F(1)² conjugate(F(2))/(1−ω^(−3)). At n = 3 multiply by (1−ρω)³ to recover F(1)³, again the product of 97. The complex value of ρ is a device for comparing polynomials. The local rule uses only real positive gains.

Thus **every prime length** in the stated range and beyond must separate in exact arithmetic at 1/e. Subtracting a constant leaves the nonzero Fourier coefficients unchanged. Coding the input with ±1 multiplies each of them by two. Both retain the same prime guarantee. This is a sufficiency proof. The extra information can also distinguish composite rings.

For odd n even the three exact polynomial comparisons should agree for every pair of masks. Apply the limit at each nonzero k. A triple pole occurs if 3k = 0, otherwise a double pole gives the product at k,k,−2k. For rational masks doubling is an invertible substitution on the nth roots of unity, so F(k) vanishes exactly when F(2k) does. Where the products are nonzero, the ratio rₖ of two masks' Fourier magnitudes satisfies r₂ₖ = rₖ^(−2). Doubling cycles through a finite set, forcing every rₖ = 1. Thus all nonzero powers agree. Their sum gives m(1−m) by the binary constraint. The value at ρ = 0 gives m, 2m−1 or m(1−m)(1−2m) respectively, which fixes m even in the centered case. The mean and all powers determine the filtered quadratic mean at every gain. Expanding a change of origin in the cube now gives the same polynomial distinctions for all three codings. The argument does not apply at an arbitrary single algebraic gain.

## What was already seen

This is a follow-up to exploratory checks, not a blind search. Before writing this plan we checked n ≤ 18 at the five rational gains and g and compared coefficient lists. For the raw cube, 1/e first tied at 12, and all five rationals gave the same numbers of distinctions through 18. At 16 the full triple portrait lost four distinctions and the full-lap polynomial lost eight. The shorter 10-, 11-, 13- and 14-tick readings lost only four, while 12 and 15 lost eight. This reversal was found in a scan of lengths from floor(2n/3) to n for 6 ≤ n ≤ 16. We also found an exact raw tie at g on 17 slots and a signed tie at 1/2 on 13 slots. Retain these and the other exploratory results. The altered quadratic gains, n = 19 and finite precision comparisons are new tests.

## Decisions and evidence

1. For every grouping save the number of classes, distinct outputs, isolated classes and largest tie in `classes.csv`. Test whether the raw cubic at 1/e separates **every** pair distinguished by the full 3-deck at odd n up to 19. Separately test whether all five rational gains preserve its distinctions there. Compare both partitions for the three exact codings on odd lengths. At 16 require actual recovery of the distinctions at 10 ticks and loss again at 16. Compare with [97's window counts](../97-bispectrum/windows.csv), including the shorter windows' own spatial limit. The full raw quadratic curve should recover all pair counts by the same pole argument, or by reading off the coefficients of the one-sided sum.
2. Test whether the 17-slot tie disappears at **both** g±0.001 and whether either produces **any** new prime-size ties through 19. It is possible for a root of an integer difference polynomial to disappear under an arbitrarily small perturbation. This tests exact equalities and a specified neighborhood, without a claim about a privileged constant.
3. In `precision.csv` use the same bit budgets as [97](../97-bispectrum/resolution.csv), 8, 12, 16, 24 and 32. Quantize the raw cube and maximum uniformly on [0,1], and signed and centered cubes on [−1,1], with internal boundaries in the higher bin. Use all full-lap gains for each reading. Test if any 16- or 32-bit raw cubic separates **all** classes on 19 slots. Compare isolated fractions with 97 and with just storing the word. Physical ranges differ. These are limits on output precision alone.
4. In `examples.csv` retain witnesses from the earlier 9-slot tie and 13-slot launch of 97, a 12-slot triple ambiguity, the 13-slot signed and 17-slot golden ties, and the reflected 16-slot pair with integer masks 1139 and 1649. Include all memory lengths for the last at 1/e. Save actual scores and compare polynomial, full triple and selected triple counts.
5. Use integer coefficients and reduction in the field of √5 or exact rational evaluation for all algebraic comparisons. For 1/e use polynomial equality directly. Bound bin uncertainty with rational enclosures of e and √5 and check any exact boundaries separately. Independently rebuild mask classes and evaluate the filter using a high-precision recurrence. Keep all discrepancies visible. No Fourier filtering is part of the device. Neither a proof of exact distinguishability nor enumeration demonstrates a stable decoder or a physical counter.
