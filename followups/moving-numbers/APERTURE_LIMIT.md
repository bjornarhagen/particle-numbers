# Why a finite-width measurement can miss the exact answer

Experimental · [Point criterion](SIMPLE_ZERO.md) · [Concentrating tests](aperture_limit.py) · [Finite averaging checks](aperture_moments.py)

**Even when an exact point reading works, any finite list of ordinary spatial averages can give precisely the same ideal mixed measurements for two different real products.** No measurement noise or restriction on the decoder is needed for this conclusion. We allow arbitrary smooth signed inputs. The [finite integer guarantee](CROSSING_WINDOW.md) uses a spacing between possible answers that the present problem lacks.

An average here integrates against an integrable density. The result allows either sign, overlap and different widths. An ideal point evaluation has a point mass and falls outside this class.

## First, a bound relative to silence

Use the [normalized mixed profile](STABLE_CHOICE.md) V. If a bounded functional on profiles recovers D₀, analyticity in the separation requires

    A(f)=1,     A(f F^(2j))=0    for every j≥1.

Thus A must read one on every f(1−F²/M²)^m with M=max|F|>0. The same condition holds for a nonlinear decoder with bounded gain at silence after the [linear extension argument](ORDINARY_GAIN.md). Here and below a zero carrier already fails.

The test profiles are bounded by |f|. They tend to zero wherever F≠0. Where F=0 but f≠0 the zero is isolated, so there are at most countably many such points. Consequently the profiles tend to zero in every integral norm Lᵖ with 1≤p<∞, by dominated convergence. Any finite collection of integrable weighted averages tends to zero as well. A bounded rule for D₀ in either of these norms is impossible.

The test profiles need not be individually realizable. The conditions on A are forced by its values on realizable kernels. On a level interval around a crossing the rescaled tests reduce to (1−t²)^m. Their value at zero stays one while their mean and energy shrink. The code also calibrates up to eight nested averages to kill successively more even powers. Every such finite calibration leaks a later power.

## Exact coincidences with finitely many averages

Fix a nonnegative smooth first input g of area one in the interior of its slot. Let the second input h vary. Its vector of ideal mixed measurements is linear in h. If the target ∫h were determined by that vector, it would vanish on the kernel of the vector map. It would therefore be a linear combination of the measurements, since the image is finite dimensional. This remains true for bounded amplitude and slope restrictions by scaling down any proposed difference.

Call the resulting weighted average A. Let K(d) be the normalized spatial kernel for a unit point at separation d and put H(d)=A(K(d))−1. Integrating first against test pulses h shows that

    ∫ g(z) H(y−z) dz = 0

on the interior of the second slot, hence everywhere by analyticity. The actual slot coordinates satisfy z∈[0,1]. The factorials in the [kernel series](RELATIVE_SERIES.md) imply |H(w)|≤C exp(B√|w|) for complex w and suitable constants. Indeed the absolute series is bounded by a constant times Σ (a|w|)ᵏ/(k!)², which is bounded by exp(2√(a|w|)) using the square of the exponential series.

Since ∫g=1, subtract the zero average from H(y) and use the fundamental theorem of calculus. This bounds |H(y)| by the supremum of |H′| within distance one on the real line. Every derivative has the same zero average. Iterating n times and applying Cauchy's estimate on circles of radius 2n gives

    |H(y)| ≤ n! (2n)^(−n) C exp(B√(|y|+3n)).

The right side tends to zero. Thus A(K(d))=1 for all d. The earlier concentrating tests rule out such an average. There must exist a smooth second pulse with nonzero integral whose measured vector is zero. Replacing it by silence changes the answer while preserving every measurement.

This last argument uses exact mixed data. The [nonlinear follow-up](APERTURE_COLLISION.md) treats actual finite-amplitude waves on a particular carrier.
