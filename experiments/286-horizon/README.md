# 286 · Even a randomized second snapshot leaves a risk

**On a fixed nonresonant ring, two site images have a positive
average error floor for the magnitude of winding.** This holds
for any fixed upper limit on the time of the second image.
At three to six sites it holds even if the waiting time is
unlimited. No numerical size for the floor is claimed.

The state is drawn uniformly from complex unit rays, the Haar
distribution. Start with exact site intensities at time zero.
A rule can inspect these, use an independent random seed, choose
when to look again, then report the magnitude of the initial
polygon's winding. Giving up counts as an error. Use the known
nearest-neighbor dynamics of [280](../280-snapshots/).

The lower bound remains positive if we count mistakes only for
states with both a positive margin from the polygon to zero and
every Fourier amplitude above a fixed positive threshold. The
proof supplies existence of such thresholds. They may depend
on the length, twist and allowed time window.

## Why one ambiguous pair was insufficient

[282](../282-twoframes/) found different turns for the same two
images at every possible second time. Its pairs started with
uniform site intensities, an event of probability zero for this
distribution. Those examples alone did not bound the average
mistake rate.

The [inverse branch argument](PLAN.md#how-to-certify-positive-average-risk)
finds an open set of second images with two possible explanations.
On each branch the phases vary smoothly with the readings.
The labels differ, and the distribution gives both branches
a positive density throughout a smaller box. Whichever answer
the rule chooses, it must lose a positive amount of mass.

This persists in a neighborhood of the observation time and the
first list. A finite cover of the allowed times gives one region
of **first** lists where every possible choice of second time
still carries a common risk. This also explains why randomizing
cannot evade the lower bound.

## Why five sites challenged the proof

At zero twist, arbitrarily late times can bring the five Fourier
multipliers as close as desired to

    (1, −1, −1, −1, −1)

up to a common phase. There, every pure mode fails the ordinary
derivative test used in the bounded-time proof.

Remove an overall minus sign. In site coordinates this operation
subtracts twice the mean from every value. Take Z=exp(2πi/3)
and use these waves divided by √5,

    (1, Z, conj Z, Z, conj Z)
    (1, Z, conj Z, conj Z, Z).

Their first site intensities are identical. The sums are both
−1 before normalization, and the real parts agree at each site.
Thus the second images agree too. One polygon turns once and
the other zero times. Their phase derivatives are invertible.
So the candidate late-time escape actually has an open ambiguity.

At [three through six sites](PLAN.md#how-to-pass-an-exceptional-point)
we can cover a compact set containing every limit of the
propagators. Near shifts and some related cases we give the
observer extra limiting readings by rescaling small differences.
Even these leave ambiguity. At seven and above we have only
the bounded-window argument. The bound could shrink as the
window grows.

## Checks

Both implementations passed all 146 [length tests](conjugates.csv)
and 353 [controls](controls.csv) with no scoring pilot.
[horizon.py](horizon.py) used exact roots of unity for direct
propagation. [check.py](check.py) checked the special cases
through trigonometric identities, real phase derivatives and
integer relations. For the three- and five-site phase equations,
the common solutions form a subgroup of the kernel of every
nonsingular integer block. Its order must divide each absolute
determinant by the lattice index formula. The listed solutions
reach the resulting bound.

The tests included singular phase limits and an identity control
where a proposed six-site derivative coefficient vanishes.
A separate check of the mixed examples gave absolute phase
Jacobian determinants √3/8, 1008/3125 and 9/256 at four, five
and six sites respectively, at unit site magnitudes with site
zero's phase fixed and reading omitted.

The bound applies both to one [fixed time and an adaptive choice](PLAN.md#fixed-time-versus-an-adaptive-choice).
It leaves their relative optimum open. With three adaptive frames
the uniform-accuracy result of [280](../280-snapshots/) permits
arbitrarily small error on these margin classes.
