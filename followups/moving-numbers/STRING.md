# How to send the record down a line

Experimental · [Impulse checks](string_memory.py) · [Normal modes](modes.py) · [Reciprocal probes](PROBES.md)

**A free end of a line can convert a sequence of pushes into a moving sum.** Every link is an ordinary unit linear spring in the discrete update. A mass farther along the line sees the same sum later. The answer changes again when a reflection reaches it.

Use L unit masses numbered 0 through L−1, initially at rest at zero. Each neighboring pair gives equal and opposite kicks proportional to its displacement difference with coefficient 1. An additional impulse q(t) acts at the left end before the drift at tick t. Write P(t)=Σ_{0≤s<t}q(s), zero for t≤0. Before any reflection from the far end, position u satisfies

    uⱼ(t) = P(t−j).

Substitution gives the interior equation uⱼ(t+1)=uⱼ₋₁(t)+uⱼ₊₁(t)−uⱼ(t−1). At the free end the missing left neighbor is replaced by u₀(t). Since u₁(t)=u₀(t−1), the update there simply adds q(t). This proves the formula on a half-line.

On the finite free line the answer is the sum of P(t−r) for distances

    r = 2mL+j  and  2(m+1)L−1−j,     m = 0,1,2,…

Only finitely many terms contribute. Reflection about each half-integer boundary makes the ghost value equal to its neighbor. Paired reflected waves cancel the boundary error there, with just the original q at the left end. Equivalently, reflect the initial impulse at 0 to −1 and repeat that pair with period 2L. This verifies the finite formula by linearity. A unit push at time zero first gives 1 at time j+1 and then 2 at time 2L−j. The recording interval before the first return is finite.

The cosine eigenvectors of the free path give a separate test. For the unit impulse, sum t/L and the terms

    (2/L) cos(πk(j+1/2)/L) cos(πk/(2L)) sin(tπk/L) / sin(πk/L)

for 1≤k<L. The first term is center-of-mass drift. A permanent stationary memory on the whole finite path would be a poor description.

## Physical assumptions

The unit coefficient in this update sets one site per tick. [Smith's treatment of digital waveguides](https://arxiv.org/abs/physics/0407032) gives the wider background for exact traveling waves in the finite-difference scheme. Here a one-percent change in stiffness or an extra spring to ground breaks the exact plateau. The equations for an actual mechanical chain with continuous time require independent checking.

The applied q here is a test signal. A calculation still has to generate each impulse, account for recoil, and read the moving answer before any unwanted return. The next test connects this line to the arithmetic path.
