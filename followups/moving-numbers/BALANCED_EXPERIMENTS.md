# When does an invertible measurement tell us enough to stop?

Experimental synthesis · [First table](ONE_VIEW.md) · [Second table](SIX_RECEIVER.md) · [Verifier](balanced_experiments.py) · [Control](balance_examples.py)

**A linear count experiment needs both an inverse and a strictly positive way to combine the counts into the known weight.** The second condition supplies the stopping rule. It is a direct application of [Stiemke’s alternative, result 17 in K. C. Border’s notes](https://kcborder.caltech.edu/Notes/Alternative.pdf#page=7).

Let X be any nonnegative integer column with at least two coordinates, W=wX for a fixed strictly positive integer row w. Grant W before starting. In independent chambers the only observations are identical unit steps from zero to the respective entries of MX, where M is a nonnegative integer matrix. Every step eventually occurs but arbitrary finite delays are possible. There is no last-step signal.

The following two conditions together are necessary and sufficient for guaranteed finite recovery of every X.

1. M has full column rank.
2. Some strictly positive row p satisfies pM=w, allowing a common rescaling of the stopping equation.

Indeed, at current counts y wait until py=W. Strict positivity forces y=MX, and the rank gives uniqueness.

## Why the two tests are necessary

If any nonzero integer z has wz=0 and Mz≥0 coordinatewise, split it into positive and negative parts. The parts are two different inputs of the same weight. Every step in the smaller record can be matched in the larger. The observer cannot tell whether the smaller record is complete or the larger record is delayed. The same obstruction over the reals implies an integer one. Impose the same zero coordinates of Mz and wz, approximate within this rational linear subspace by a rational vector retaining all strict signs and a nonzero coordinate, then clear denominators.

Thus M is injective on the kernel of w. The subspace V=M(ker w) contains no nonzero vector with all entries nonnegative. By the alternative above it has a strictly positive orthogonal vector p. One can also see this by taking a closest point of the probability simplex to V and subtracting its orthogonal projection onto V. The residual is nonzero and its inner product with every simplex vertex is at least its own squared length, by first-order optimality. Hence every component is positive.

Now pM annihilates the kernel of w, so pM is a multiple of w. The multiple is positive by nonnegativity and since M cannot be zero. Rescale to one. Any kernel vector of M must now belong to the kernel of w, where injectivity was already shown. This proves full column rank.

## Control

For w=(1,1,2,2) measure i, i+a, b, c. The matrix is invertible. The readings on A are a prefix of those on I. Their equal weights cannot close the gap. In the [stock search](ONE_VIEW_SEARCH.md), the verifier constructs explicit ambiguous inputs for all 368 invertible but unbalanced choices among 495 sets. The 115 singular sets and 12 balanced ones account for the rest.

The test is for independent streams of identical steps. It excludes additional event pulses, fixed deadlines, input promises and correlated orders. It provides a way to reject unsuitable linear experiments before running large simulations.
