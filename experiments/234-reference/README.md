# 234 · Use part of the ring as a phase reference

**Three density images at the same delay can determine the
initial winding** in the ideal free ring model, even with
bounded errors and no angular frequency cutoff. They require
repeated preparations, two known changes of phase, and prior
bounds on density and kinetic energy. The image count hides a
substantial cost in angular resolution and imprint strength.

Consider a wave of unit magnitude with phase −2θ+4 sin θ.
The sine adds no net turns. At a delay π/7 the wave mixes groups
of seven equally spaced angles. Adding up the shortest phase
changes between those seven angles gave **+1** in our test.
Following the phase changes as the whole group moves around
the ring gave the correct answer **−2**.

## How to read three images

Choose a delay π/P in the units of [201](../201-movies/). The
measurement exploits the mixing of P input angles spaced one
Pth of a lap apart, as in [231](../231-kick/).

1. Leave one preparation unchanged. In the other two change
   the phase over the first Pth of a lap by +120° and −120°,
   tapering the change to zero at the edges. Each group then
   contains just one reference angle whose phase we can adjust.
2. At each output angle the wave from this reference interferes
   with the sum from the other angles. Combining the three
   densities recovers both parts of the complex interference
   term. A Fourier sum across the P outputs separates the
   other angles, giving each phase relative to the reference.
3. Form the phase differences between neighbors in each group.
   Move the group around the ring in small steps. At each step
   add or subtract whole turns to keep each difference as close
   as possible to the previous one. The [error bound](PLAN.md#lift-the-phase-differences-without-rounding-each-one)
   ensures the nearest choice is correct.
4. Sum all P corrected differences in one group. Errors in
   the reference phases cancel because each appears once
   with each sign. The sum in turns gives the winding modulo
   P. A bound on the initial kinetic energy resolves which
   integer it is.

## How dense a camera?

For a wave u of mean density one let ρ>0 be a known lower
bound on density and κ an upper bound on the mean of |u′|².
The ratio R=κ/ρ bounds winding squared. Use P at least two
and larger than twice the integer part of √R. With N an
integer multiple of P and at least 2P, the [sufficient
designs](PLAN.md#what-the-camera-must-resolve) are

| Readings per image | Minimum N | Allowed error per reading |
| --- | ---: | ---: |
| Equally spaced points | 32 R | 3ρ/(8P) |
| Means over equal contiguous bins | 256 R | 3ρ/(32P) |

These are absolute errors. The bin result also uses an upper
density bound to set the transition width. Timing, alignment
and the phase patterns must be exact.

For [wave A](../201-movies/) use P=9, ρ=.32 and κ=6.92.
The [calculation](margins.csv) calls for 693 point readings
per image with errors at most 1/75. With full bin averages it
calls for 5,544 readings with errors at most 1/300.
The phase must rise from zero to 120° within 1/144 of one
bin. The two imprinted waves gain at least 68,124 units of
kinetic energy on average, compared with 6.92 initially.
This is a sufficient mathematical design. It could drive
the gas far outside the thin free ring approximation.

## A lower cost with five images

This is an **analytic extension after scoring**. The eight
table rows test only the three-image design. Take two separate
pairs of opposite imprints, sharing the unchanged image. As
before, put δ=2π/P. The first pattern occupies [0,δ] and
the second occupies [δ/2,3δ/2]. Use a cubic transition of
width δ/4 at both ends of each. Each pattern now has a flat
middle of width δ/2. Together they cover all groups.

Choose the number L of bins per arc divisible by four. Then
the switch points δ/4 and 3δ/4 fall on bin edges, so each
whole bin uses one flat region. For group angles x+kδ with
0≤x<δ, choose the pair and its reference as follows.

| Range of x | Pattern | Reference angle |
| --- | --- | --- |
| 0 to δ/4 | Second | x+δ |
| δ/4 to 3δ/4 | First | x |
| 3δ/4 to δ | Second | x |

At each switch either adjoining choice works. Cyclically
relabel inputs and outputs so the selected reference is first.
The kernel depends only on their index difference. Rotate
the recovered links back to their original order before
following them around the ring. A change of reference affects
only the choice of common phase within a group. The same
per-link error bound and the cancellation in each sum apply.

There is no transition error inside a selected bin. Thus
2Pε/3≤ρ/8 suffices, allowing **ε≤3ρ/(16P)** at the same
minimum bin count, rounded up to a multiple of 4P. Substituting
δ/4 for the width in the [cost integral](PLAN.md#what-does-the-imprint-cost)
gives peak slope 2P and mean squared slope 16P/15. For A
we can keep the 5,544 bins. The peak slope drops from
399,168 to 18. Each opposite pair gains at most 27.648
energy units on average using the density ceiling 2.88.
The high angular sampling requirement remains.

## Where the guarantee breaks

* At P=7 uniform waves with −3 and +4 turns can give identical
  images under any phase masks on that clock. A bound R=16
  admits both. At R<16 they cannot both qualify. The same
  construction shows the [clock cutoff is sharp](PLAN.md#two-exact-failures)
  for uniform density at every P.
* Even at P=8 with R below ten, 32 point readings can miss a
  turn. Between the first two inputs, one wave turns forward
  by half a lap and the other backward by half a lap. They
  then turn forward by half a lap along the rest of the ring.
  They agree at all sampled inputs. The output readings are
  identical. This gives no optimal count of camera points.

## Checks

[All eight designs](controls.csv) recovered the winding in
each group with signed errors at the stated limits. For the
bin simulations we used [discrete weights](PLAN.md#tests-fixed-before-scoring)
including readings inside the transition. The proof covers
uniform integration over the full bins as well. The largest
observed phase error was below .137 radians. The raw column
uses the shortest differences. The last sixteen rows check
indistinguishable pairs, with their windings in W and other.

[reference.py](reference.py) uses a quadratic phase sum and
[check.py](check.py) propagates the discrete Fourier components
and independently follows the phase differences. Run
`python run.py 234` to regenerate and
`python -B experiments/234-reference/check.py --details` to
verify. The tests use synthetic inputs throughout.
