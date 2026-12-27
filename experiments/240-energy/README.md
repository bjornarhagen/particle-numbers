# 240 · Halve the phase change and save three quarters of the energy

With full, uniformly averaged pixels, the [five-image method
of 234](../234-reference/#a-lower-cost-with-five-images)
can use **±60°** phase changes at the error allowance given
there for ±120°. The mean kinetic energy added by each pair
of opposite imprints falls by a factor of four. This guarantee
keeps the original camera resolution and assumes the same
ideal free motion on a thin ring.

## How much accuracy does a smaller imprint need?

Take one image with no imprint and two pairs of images with
opposite imprints on two overlapping arcs. At time π/P, each
image mixes groups of P input angles. Select the pair in
which one member of a group sits in the flat middle of an
imprint. This input acts as a phase reference for the others.
The [plan](PLAN.md#two-shifts-of-a-phase-pattern) gives the
alignment and kinetic energy requirements.

Making the phase change smaller reduces the difference between
images. For magnitude α set h=1−cos α and let ρ be a known
positive lower bound on the initial density, with mean one.
The [new bound](PLAN.md#keep-the-exact-noise-cost) allows
absolute error up to 3ρh/(8P) per reading. To get this
improvement we bound the average change from the center
over the two halves of a pixel. Both halves must share one
kinetic energy budget.

For [wave A](../201-movies/) use P=9, 5,544 angular bins
per image, density floor .32 and ceiling 2.88.

| Imprinted angle | Allowed error | Upper bound on mean added energy |
| --- | ---: | ---: |
| 120° | 1/50 | 27.648 |
| 60° | 1/150 | 6.912 |
| About 19.2° | 1/1350 | 0.707 |

The initial kinetic energy is 6.92 in these units. The table
uses the new bound throughout. The earlier 120° proof allowed
1/150. The final row chooses h=1/(2P). With this choice, the
mean squared phase slope stays below 4/15 however large P
gets, and its limit is 12/(5π²). With a fixed density ceiling
the mean added energy therefore stays bounded. Peak slope
still grows as √P and the error allowance shrinks as 1/P².

## How to make this calculation fail

Take uniform input and P divisible by four. On every other
output in a group, reverse the sign of the measurement error.
Choose the modified images' errors opposite to the unchanged
image, with the [specified starting sign](PLAN.md#energy-and-an-exact-failure).
At error h/P one estimated product becomes exactly zero.
The reconstruction needs to divide by its magnitude. This
breaks that procedure. We have no proof that the whole set
of noisy images is ambiguous or that another procedure
would need the same energy.

## Checks

The [33 settings](designs.csv) include P from 4 to 1,024.
For the shrinking angles the mean squared slope was within
1% of its limit from P=9 on in this grid. The failure
threshold applies only to rows marked applicable.

In [12 full-bin tests](controls.csv) all groups recovered the
correct winding at the stated error limits using the signed
errors in the plan. The largest observed phase error was
under .171 radians. [energy.py](energy.py) integrates each
selected image using the angular mode pairs. [check.py](check.py)
integrates the input products directly and adds the transformed
measurement errors. Regenerate with `python run.py 240` and
verify with `python -B experiments/240-energy/check.py --details`.

### Why keep the angles in physical order?

Every `raw_misses` count was also zero. This diagnostic omits
the step that puts angles back in physical order after choosing
the reference. A cyclic permutation within a group preserves
the sum. It only matters if following the links in the wrong
order changes which whole turns are added to their phases.
For a uniform plane wave the ideal links are even identical.

Here is an analytic counterexample found **after scoring**.
Use u=exp(3i sin θ), P=5, L=16,384 and no noise. The winding
is zero and R=9/2. With δ=2π/5 the true phase increment is

    d(θ)=3[sin(θ+δ)−sin θ],
    d(θ+δ)−d(θ)=−H sin(θ+δ),       H=12 sin²(δ/2).

In the wrong order, sector k starts with d(x+(k+1)δ) until
x=δ/4 and switches to d(x+kδ) for the rest of that sector.
Thus the limiting jump at the switch is H sin((k+5/4)δ).
The jump into the next sector is −H sin((k+2)δ).

For k=0,…,4 the switches require whole-turn corrections
−1,0,+1,+1,0 to follow the nearest phase. The four intervening
sector boundaries require 0,0,−1,0. These follow by testing
the jumps against ±π. The closest jump magnitude to π is
H sin(3π/10), above 3.35. Finite bins cannot change any
decision here. The [bin bound](PLAN.md#spend-the-kinetic-bound-once-across-both-half-bins)
has χ<.047, giving product phase error below .023 radians.
Four such errors plus the displacement to the actual bin
centers, at most 6Δ since |d′|≤6, total less than .1.

Accumulating the corrections from zero gives 0,−1,−1,−1,0
in the first quarters and −1,−1,0,0,0 in the remaining
parts. Their sums modulo five give **+2 and −2**. Restoring
the physical order gives zero throughout.
