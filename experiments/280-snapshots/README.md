# 280 · Three views of the ring can identify the whole wave

**With at least three occupied Fourier modes, three site snapshots
suffice at every nonresonant twist.** Start at time zero, take
another snapshot a short fixed time later, then choose the third
time from the two lists. On an untwisted ring this works at
every odd length from three onward. At even length the untwisted
movie can remain ambiguous forever.

Use n≥3 labelled sites, identical copies and exact probabilities.
Use [275's nearest-neighbor evolution](../275-movie/) with the
same phase convention and known hopping twist φ. Only site
intensities are measured here. We identify a pure state up to a
single common phase. An occupied Fourier mode means a nonzero
coefficient. There is no prescribed lower bound for its size
in the exact result.

The twist is **resonant** when n/2−nφ/π is an integer. Then a
conjugate wave with its frequencies reflected about a specified
center gives identical site intensities at every time. This can
happen with all frequencies occupied. With just one or two modes,
even a nonresonant movie can fail. For example interchanging
3 and 1 on modes 0 and 1 leaves the movie unchanged while the
initial winding changes from zero to one.

## An example with three occupied modes

At three sites and zero twist, start with one of these waves
divided by √3,

    (1, 1, i)           or           (1, 1, (−3+4i)/5).

These two appear identical in the first two snapshots below.

| Time | First wave's three probabilities | Second wave's three probabilities |
|---|---|---|
| 0 | (1,1,1)/3 | (1,1,1)/3 |
| π/6 | (1,1,25)/27 | (1,1,25)/27 |
| π/3 | (5,5,17)/27 | (13,13,109)/135 |

To check, multiply the mean of the three site values by exp(3it)
and leave the deviations from that mean alone. This removes one
irrelevant common phase from the evolution. The example shows a
third view separating this pair. The general procedure chooses its
time after seeing the data.

## Why three can work

1. **Two frames leave a finite list.** By [272](../272-adaptive/)
   it suffices that every square minor of the propagation matrix
   be nonzero. The proof counts shortest paths of particles that
   move one step at a time without collision. Flow across a single
   edge fixes the net flow across all the others. A median gives
   the shortest paths. On an odd ring there is only one optimal
   net flow. On an even ring two can tie, but at nonresonant
   twists the two complex contributions cannot cancel.
2. **Any two remaining states differ somewhere in time.** The
   spatial harmonics of the observed intensity separate the
   products of distinct modes by their time frequencies. At least
   three occupied modes then determine the missing magnitudes.
   This also explains why n fixed frames at times 0, 1/2, …,
   (n−1)/2 would suffice.
3. **One time can separate the entire list.** In a short interval,
   each competing pair has only a bounded number of additional
   coincidence times. Take more possible times than the sum of
   these bounds, then choose one that no pair forbids.

The [explicit times and proof](PLAN.md#one-more-snapshot) are
conservative. For three sites the first spacing given there is
1/144, with a menu of 46 possible third times. At eight sites
the guaranteed spacing for φ=π/16 is already below 10⁻²¹.
This is an existence guarantee for exact readings.

With those first two times a single set of observations can still
leave **every possible regular winding**. Start with equal site
intensities. Each pure Fourier mode gives that same list at both
times. A small change of the second list can keep a nearby
solution on every regular winding branch while filling all the
previously empty modes.

## What accuracy costs

With fixed n and nonresonant twist, a positive lower bound on
the third-largest Fourier magnitude gives a uniform accuracy
guarantee for three adaptive frames by compactness. The
[quantitative bound](PLAN.md#an-explicit-bound-for-n-fixed-frames)
uses n fixed frames. It deteriorates near sparse waves and near
a resonant twist. Both effects are real.

* Add a third amplitude u to (3,1) and (1,3), then normalize.
  For 0<u≤1/4 the windings remain distinct, but at every time
  the sum of absolute site probability differences is at most
  8u/(10+u²).
* At a resonant twist take two different full-support waves
  with the same movie. Changing the twist by h gives differences
  at most 8|t h| at time t. Over any fixed observation window,
  these remain small as h tends to zero.

The wave's winding also needs a margin from a segment through
zero. [201](../201-movies/) uses a different physical law and
a continuous, band-limited ring, where two well-timed profiles
can suffice.

## Checks

No numerical pilot. Both implementations verified all 11,446
[minors](minors.csv) through eight sites up to complementary
size and 374 [controls](controls.csv), with no misses. Of 1,870
ties between two optimal flows, 1,196 gave unequal path counts.
Even a relative minus sign would leave a nonzero leading term
in those cases. The tests also compared temporal frequency ties
through 24 sites and checked the three-site and small-amplitude
examples. [snapshots.py](snapshots.py) counts paths by moving
occupied sites. [check.py](check.py) independently expands
determinants of single-particle transitions.
