# What selects one ordinary reading when every moment is retained?

Experimental · [Ideal profile](RELATIVE_SERIES.md) · [Finite arithmetic](FORGET.md) · [Point masses](full_reading.py) · [Powers](reflection_check.py)

**Keeping all the information changes the uniqueness question.** Every finite list of truncated polynomial coefficients admits just one nonzero additive and multiplicative real reading. On the full distribution, a whole family of readings is possible. Requiring the same answer after reversing the internal coordinate selects the ordinary total again.

## State the operation first

The [mixed wave response](RELATIVE_SERIES.md) determines the distribution of y−z weighted by g(z)h(y). With both inputs in the same orientation this is a correlation. Assign the first input the reversed coordinate, the second the forward coordinate and remove the known slot spacing. Now the recovered distribution represents the sum of the two local coordinates. Its mathematical product law is convolution.

Here we study that law on all compactly supported finite signed measures on the real line. This extension includes point masses, addition of signed signals and outputs with larger supports than the input slots. The original moving detector does not automatically prepare those outputs for another encounter. This is a model of what the ideal information can mean.

## Classifying the scalar readings

Let a nonzero real reading preserve addition and convolution. Assume continuity under weak convergence with all supports in any one fixed bounded interval. This means convergence of the integrals against continuous test functions there. It also gives real linearity by approximating scalars by rationals.

A unit mass at zero is the identity and must read one. Write w(x) for the reading of unit mass at x. Then w(x+y)=w(x)w(y). Since w(x)w(−x)=1 and w(x)=w(x/2)², it is positive. Taking logarithms gives a continuous additive function, hence w(x)=exp(cx) for some real c. Finite sums of point masses approximate any allowed measure by partitioning its support. Thus every reading is

    L_c(μ)=∫ exp(cx) dμ(x).

Conversely these all work by factoring the exponential of a sum. This is the familiar [Laplace transform and convolution principle](https://dlmf.nist.gov/1.14) applied on the whole line to bounded supports.

If the same reading must ignore reflection x↦−x for every input, w(1)=w(−1) forces c=0. The same conclusion follows if the readings of a unit pulse must remain uniformly bounded however far it moves in either direction. Either additional requirement picks out total mass. Conditioning the readout of that total from [velocity data](ORDINARY_GAIN.md) is a different problem.

## What happens to a zero?

Take a unit mass at 1 minus one at 0. Its ordinary value is zero. The reading weighted by 2ˣ gives one and gives one on every convolution power. Reflection changes that reading to −1/2 for the original state. Its kth power has all divided moments below k equal to zero and kth divided moment one, by expanding (exp(t)−1)ᵏ.

Through degree two this zero has a visible square and an invisible cube. The cube remains present when higher moments are kept. More generally a nonzero compact signed measure cannot have a zero convolution power. Some moment must be nonzero by polynomial approximation. Its first nonzero divided moment gives a nonzero leading coefficient in every positive power of the moment series.

The choice to stop retaining coefficients creates the vanishing powers. The choice to ignore orientation selects the ordinary total in the larger algebra. Neither choice proves which measurements nature prefers.
