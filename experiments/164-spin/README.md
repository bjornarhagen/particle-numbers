# 164 · Does a turning field carry electron spin?

**Our scalar wave can have half a unit of charge in a chosen scale and still return to exactly the same field after a full rotation.** To get the sign change of spin ½ we must change how rotations act. To get the observed electron terms we also need a rule for exchanging two electrons.

## Try a second turn

Put u=exp(i m x) on a ring of length 2π with initial velocity iωu. The integer m counts the turns around the ring. The charge per unit length is initially ω. We can tune it continuously. For the [damped wave](../153-odd/) the total charge Q=∫ Im(conj(u) u_t) dx obeys Q′=−γQ. The spatial derivative term integrates to a real number by periodicity. The force multiplier 1−|u|² is real as well.

A spatial rotation by θ multiplies that initial mode by exp(−i m θ). An internal phase shift by α multiplies it by exp(iα). Each becomes the identity at a full turn. Choosing ω=½ changes neither operation. Choosing m=½ breaks the periodic boundary condition.

A [spinor](https://bohr.physics.berkeley.edu/classes/221/1617/notes/spinrot.pdf#page=2) has two components. For a rotation about the chosen axis they acquire phases −θ/2 and θ/2. At a full turn **both components change sign**. At two full turns the signs return. Squaring lengths alone misses the change. Combine the rotated amplitude with a coherent reference left unchanged and divide the sum by two. The squared length then goes from one to zero and back to one for a unit spinor. This assumes precise control of the relative phase.

| Operation | Effect of 2π | Effect of 4π |
|---|---|---|
| Turn the scalar ring, any m | Same field | Same field |
| Turn a spin ½ state | Opposite sign | Same state |
| Turn k spin ½ factors together | Factor (−1)^k | Same state |
| Advance the frequency angle in the grid formula of [151](../151-axis/) | Same multiplier | Same multiplier |

[151](../151-axis/PLAN.md#2-a-grid-version-using-angular-modes) used the same polynomial Uₖ as a spin calculation. The argument resolves the resemblance. The trace for spin k/2 is Uₖ(cos(θ/2)). The grid multiplier is Uₖ(1−b+b cos θ). The latter returns to k+1 after each full turn of that frequency angle. The spin trace equals (−1)^k(k+1) at 2π. See [rotations.csv](rotations.csv) for exact comparisons. The final column is the average squared length with a reference over an orthonormal basis. It is blank for the grid polynomial.

## The exchange test

A p subshell has three orbital projections m=−1,0,1. Give each two spin choices. Two electrons have a combined sign of +1 under a full rotation, whichever rule we choose below. The three rules predict sharply different level lists.

| Rule for two electrons in a p subshell | Terms | States |
|---|---|---:|
| Antisymmetric, no repeated one-electron label | ¹S, ³P, ¹D | 15 |
| Symmetric, repeats allowed | ³S, ¹P, ³D | 21 |
| Keep both orders, repeats allowed | All six | 36 |

The letter indicates total orbital angular momentum L=0,1,2 for S,P,D. The superscript gives the spin multiplicity 2S+1. In [LS coupling](https://physics.nist.gov/Pubs/AtSpec/node06.html) each term fills one rectangle of projections, with 2L+1 choices along one axis and 2S+1 along the other. Counting pairs of labels and taking differences along both axes recovers these rectangles. Each term gives levels with J from |L−S| to L+S in unit steps. Each J has 2J+1 magnetic states in this count.

For example, with equal spin projections the electrons in the first row need distinct orbital labels. The largest orbital projection is 1+0=1. With opposite spin projections they can both have m=1. Their sum of two now requires a singlet since no parallel-spin pair reaches two. This explains why we get ³P and ¹D. The remaining state is ¹S. The [full counts](terms.csv) also show why occupations of k and 6−k have identical term lists. The complementary set of labels has the opposite total projections.

This uses [Pauli exclusion](https://physics.nist.gov/Pubs/AtSpec/node03.html) and the [antisymmetric electron state](https://www.lehman.cuny.edu/faculty/anchordoqui/400_11.pdf#page=12) as inputs. The scalar equation supplies neither.

## Scope of this edition

This is a partial study. The public driver and checker cover rotations and exchange terms.
The comparison with neutral-atom spectroscopy and level spacings is withheld, including its
data, tests and numerical results. See the [source notes](../../ATTRIBUTION.md#data-omissions).
Run `python run.py 164` and `python -B experiments/164-spin/check.py` at the project root.
