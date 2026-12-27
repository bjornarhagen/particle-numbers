# 254 · Two turns with zero mean angular momentum

**A pure d orbital can wind twice around a great circle even when its mean angular momentum vector is zero.** For a concrete example use the angular wave

    f=x²+ω y²+ω² z²,     ω=(−1+i√3)/2.

Take the unit sphere and omit the common radial factor. The wave has eight zeros, one in each corner direction (±1,±1,±1). A small positive loop around each one makes one phase turn with the sign of xyz. These local signs cancel on the sphere. A great circle can separate the two signs unevenly.

| Circle, oriented by the indicated normal | What lies on the positive side | Phase turns |
| --- | --- | ---: |
| (1,1,1) | One positive and three negative zeros | −2 |
| (3,1,1) | Two of each sign | 0 |
| (1,1,0) | Four zeros on the circle itself | Undefined |

Conjugating f reverses the signs. On the first circle x+y+z=0 gives |f|=1/2 everywhere, so the example has a finite margin against errors in the wave. A uniform complex error less than 1/2 in the displayed units preserves the winding by straight-line interpolation.

## What the mean misses

The expectation of each component of angular momentum is zero for f. Each component couples this diagonal quadratic to terms odd in two coordinates, whose integrals against f vanish. The wave still has ℓ=2 and ⟨L²⟩=6 in units with ℏ=1.

[Xu and Wu, section 3](https://link.springer.com/article/10.1007/s44214-022-00025-7) discuss the magnetic octupole of the complex E_g doublet. We take O to be the symmetrized product of the three angular momentum components. Its expectation for f is −√3. In the same axes the [exceptional pair of 247](../247-phaseviews/) has values ∓3/2. Its turning regions agree with those of f and its conjugate. The count of turns misses the magnitude of this component.

The [calculation](PLAN.md) extends to **every pure d orbital with zero mean angular momentum**. Its real and imaginary quadratic forms have a common set of principal axes. If the state is real up to one phase, every defined winding is zero. Otherwise in the common axes, ignoring sign for the moment, the criterion is simple.

* If the three absolute components of the viewing normal can be side lengths of a nondegenerate triangle, there are two turns.
* If the largest exceeds the sum of the other two, there are no turns.
* Equality puts a zero on the circle.

Inside the turning regions the sign is the sign of ⟨O⟩ times the product of the three normal components in that frame. The directed current averaged around the circle can be nonzero even in the zero-turn region, as for (3,1,1). Turning the orbital about z through an angle with cosine 3/5 and sine 4/5 changes the result at (1,1,1) from −2 to zero. The laboratory component ⟨O⟩ changes by a factor −7/25.

## How often does it turn?

The two exact calculations agreed on these [counts](normals.csv) for each of the two conjugate pairs, using both signs of every primitive integer normal in the cube [−6,6]³. All four states gave the same counts.

| Frame | −2 | 0 | +2 | Two nodes on the circle | Four nodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 364 | 726 | 364 | 264 | 12 |
| Rotated | 320 | 1,034 | 320 | 48 | 8 |

Both fractions among the circles without nodes were within the predicted 25% to 55%. This finite grid weights directions unevenly.

A **separate geometric consequence**, derived after the test was planned, gives the exact fraction for uniformly distributed directions. In the positive octant the turning region is a spherical triangle with vertices along (1,1,0), (1,0,1), (0,1,1). Dot products of the inward unit edge normals give −1/3 in each pair, so the three interior angles equal α=arccos(1/3).

Each pair of bounding hemispheres overlaps in a region of area 2α. Summing these three areas counts points in at least two hemispheres once, plus two extra copies of the triangle. The first set has area 2π by antipodal symmetry. Thus each triangle has area 3α−π. All eight together give a fraction **6α/π−2, about 35%**. Rotation leaves that fraction unchanged.

## Even all the probabilities along one axis can miss the answer

Look at two equatorial traces with the same angular momentum probabilities about z. In units before common normalization they are

    3 cos(2θ)+i sin(2θ)+2,        3 cos(2θ)+i sin(2θ)+2i.

Each describes the same ellipse twice. Moving the center by two along its long axis leaves the origin inside. Moving by two along its short axis leaves it outside. Their pure d extensions in [the plan](PLAN.md#exact-tests-and-failure-conditions) have the same probabilities 1/11, 6/11 and 4/11 for −2, 0, +2. Both mean vectors are (0,0,6/11). Yet the windings are **2 and 0**.

For a pure d orbital, the current around any great circle has the form A+B cos(2θ)+C sin(2θ). It has strictly one sign throughout exactly when the winding is nonzero. Seven carefully chosen directional means recover those three coefficients. Each mean can be obtained from moments as (5/8)⟨L_n³−L_n⟩ for unit normal n, using the unit mean intensity convention of 254.

The two states above have identical mean A=45/44 on the equator. The margins |A|−√(B²+C²) are +15/44 and −45/44. Both decisions survive errors of up to .1 per directional mean in the seven-direction design. The [controls](controls.csv) checked all 128 extreme sign patterns, with twelve attaining the bound on the coefficient error. This is a guarantee for supplied expectations under the stated error bound. It gives no number of individual quantum measurements required to reach that accuracy.

## Checks and scope

Both [operator calculations](octupole.py) and an [independent monomial calculation](check.py) agreed for all 20 [states](moments.csv) and all eight direction counts. No forecast failed. The table reports N before normalization. Multiply each entry from Lx through C by the square root of `rad` to get the physical angular value in the stated convention.

Run `python run.py 254` and `python -B experiments/254-octupole/check.py --details`. The results concern ideal angular fields on a sphere. They supply no electron trajectory, solid-state measurement or conclusion about other angular degrees.
