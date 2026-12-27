# 164 · What would count as spin?

Three different operations can all be called a rotation. Compare a
spatial rotation of the scalar field, a change of its internal phase
and a rotation acting on a spinor. Then test which atomic facts follow
from angular labels and what extra physical inputs they need.

## Charge and two full turns

On a ring of length 2π let a smooth complex scalar obey the damped
equation of [153](../153-odd/). Define its internal charge by

    Q = ∫ Im(conj(u) u_t) dx.

Differentiate, integrate the spatial second derivative by parts over
the period and use that (1−|u|²) is real. This gives Q′=−γQ.
For initial data u=exp(i m x), u_t=iωu, any integer m and any real ω
are possible. The spatial winding is m and Q/(2π)=ω. The change of
internal phase u↦exp(iα)u is independent of the spatial rotation
u(x)↦u(x−θ). On this mode the latter multiplies by exp(−i m θ).
Both operations at 2π act as the identity for any charge. Choosing
ω=1/2 supplies a half unit in this normalization while leaving the
spatial transformation unchanged. A proposed exp(i x/2) spatial mode
fails the periodic boundary condition.

Use the [spin rotation convention](https://bohr.physics.berkeley.edu/classes/221/1617/notes/spinrot.pdf#page=2)
in which a spinor transforms about z by

    U(θ) = diag(exp(−iθ/2),exp(iθ/2)).

This imports a two-component state and a rotation law. On the kth
symmetric tensor power the dimension is k+1 and the eigenvalues are
exp(i(2j−k)θ/2) for j=0,…,k. The trace obeys the recurrence
U₀=1, U₁(x)=2x, Uₖ₊₁(x)=2xUₖ(x)−Uₖ₋₁(x) at x=cos(θ/2).

At 2π the action is multiplication by (−1)^k. At 4π it is the identity.
An isolated squared norm loses that sign. With an unchanged coherent
reference, the average squared norm of (v+U v)/2 over a unit orthogonal
basis is (1+Re(trace U)/dimension)/2. At 2π this is zero for odd k
and one for even k. In [151](../151-axis/) the **same trace polynomial**
is evaluated at 1−b+b cos θ. At 2π it is k+1 for every k. That angle
is a lattice frequency, so the presence of the polynomial does not
supply a spinor transformation law for our wave.

Check θ=0,π,2π,3π,4π exactly. Use m=−3,…,3, ω=−2,0,1/2,2 and
k=0,…,8, including b=0,1/4,1/2,1 for the kernel. Save `rotations.csv`.
Treat basis interference as an idealized phase comparison.

## Count electronic terms

Supply two spin states and [Pauli exclusion](https://physics.nist.gov/Pubs/AtSpec/node03.html).
Use one p subshell with one-electron labels (m,q) where m=−1,0,1
and q=−1,+1 is twice the spin projection. Use a closed core with
zero total orbital and spin angular momentum. With k equivalent
electrons, antisymmetric products give one state per k-element subset
of the six labels. This [exchange rule](https://www.lehman.cuny.edu/faculty/anchordoqui/400_11.pdf#page=12)
is an independent physical assumption here. The rotation argument
alone leaves a choice of exchange symmetry.

Count the sums of projections over all k-element subsets. In
[LS coupling](https://physics.nist.gov/Pubs/AtSpec/node06.html), a
term with total orbital angular momentum L and total spin S contributes
one state to each cell of the rectangle −L,…,L by −2S,−2S+2,…,2S.
Recover term multiplicities by differences along both axes on the
nonnegative quadrant. For each term use J=|L−S|,…,L+S. Check the
sum of 2J+1 against the state count. In labels such as ³P the
superscript is 2S+1, while S,P,D stand for L=0,1,2.

| k | Predicted terms | States |
|---:|---|---:|
| 0 or 6 | ¹S | 1 |
| 1 or 5 | ²P | 6 |
| 2 or 4 | ³P, ¹D, ¹S | 15 |
| 3 | ⁴S, ²D, ²P | 20 |

The particle and hole counts agree because complementing the selected
labels negates each total projection. A second calculation must recover
the same state counts independently. Check that every allowed J has
2J of the same parity as k. Save the decompositions in `terms.csv`.

Challenge the model at k=2. For symmetric exchange permit repetitions
and disregard order. Expect ³S, ³D and ¹P with 21 states, all absent
from the antisymmetric list. For distinguishable electrons keep order
and permit repetitions. Expect both lists together with 36 states.
All three models return the original two-electron amplitudes after
a 2π rotation of both electrons. Thus an integer total angular
momentum alone cannot select the observed list.

## Scope of this edition

This is a partial study. The public driver and checker cover rotations and exchange terms.
The comparison with neutral-atom spectroscopy and level spacings is withheld, including its
data, tests and numerical results. See the [source notes](../../ATTRIBUTION.md#data-omissions).
Run `python run.py 164` and `python -B experiments/164-spin/check.py` at the project root.
