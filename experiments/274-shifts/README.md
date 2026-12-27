# 274 · What prime length guarantees about hidden turns

**Prime length guarantees a finite list of states. It does not
determine the turn count.** At any length from three on, two states
can agree on every site intensity and every Fourier intensity and
still turn different numbers of times. This holds even when all
those intensities are strictly positive.

Use a ring with n labelled sites and complex values x_j. Measure
|x_j|² and |X_k|², where X is the unitary Fourier transform with
the negative exponential. Identify states differing by one common
phase. Join the sites in order by straight segments in the complex
plane, including the closing segment. The signed winding W counts
how many times this polygon goes around zero.

| Length | Every list of compatible states finite? | Same positive readings, different winding magnitudes? |
|---|---|---|
| 2 | Yes | No, the segment retraces |
| Prime ≥3 | Yes | Yes |
| 4 | No | Yes, only with a finite list |
| Composite ≥6 | No | Yes, even in one continuous family |

A **regular** polygon avoids zero on every segment. Nonzero site
values exclude zeros at vertices. Two consecutive nonzero values
can still lie on opposite rays, putting zero inside an edge. The
winding is undefined there. A continuous family cannot change W
without such a failure of regularity or a zero at a site.

## A six-site example to check by hand

Let Z be any unit complex number. Use

    1, 3Z, iZ, 1, −3Z, −iZ.

The site intensities are always 1, 9, 1, 1, 9, 1. In the Fourier
sum for even k the two anchors add and the other terms cancel.
For odd k the anchors cancel and the other terms have a common
factor Z. They cannot sum to zero since their two surviving
magnitudes before normalization are 6 and 2.

* Take Z=(3+4i)/5. The part 1 → 3Z → iZ → 1 and its partner
  through the two negative values each make zero net turns.
* Take Z=(−3+4i)/5. The first part now makes one positive turn,
  and the second makes none. Thus W has changed from 0 to 1.
* Between the two choices, at Z=i, the first part contains −1 → 1.
  This edge goes through zero. The six sites are still nonzero.

The [block construction](PLAN.md#a-moving-family-at-every-composite-length-except-four)
uses n=dh with d≥3 and h≥2. Put one anchor in each of h blocks.
Scale the moving sites by h−1 in the first block and −1 in all the
others. Over the four open quadrants for Z the winding is 0, 1,
0 and h−1 respectively. At n=60, taking d=3 hides as many as
19 turns compared with the first quadrant.

## Why prime lengths differ

At prime p the compatible list has at most binom(2p−2,p−1)
states. Normalize one nonzero site to one and use the complex
state and its conjugate as the two inputs to
[Haagerup's product map](https://arxiv.org/pdf/0803.2629#page=14).
The intensities fix the products. His multiplicity bound counts
even the complex solutions where the two inputs are independent.
The [prime support inequality](https://arxiv.org/abs/math/0308286)
also explains why the block trick fails. Two nonzero vectors
cannot occupy disjoint sets of sites and disjoint sets of Fourier
modes at the same time. See [272](../272-adaptive/) for general
pairs of bases.

There are still [ambiguous pairs at every n≥5](PLAN.md#finite-ambiguity-can-change-the-winding).
Use a real part and an imaginary part occupying disjoint frequency
sets. Reversing the imaginary part preserves both lists. The
resulting windings are +1 and −1. Now multiply both states by
exp(2πi j/n). The Fourier labels shift together. Each edge phase
increment increases by 2π/n, with room to spare before π. This
gives **2 turns and 0 turns**. At n=3 the
[rational pair](PLAN.md#three-and-four-sites) gives 1 and 0.

## Why four is exceptional

An infinite family is (1,Z,1,−Z), with |Z|=1. Every regular
polygon here retraces its edges. The
[four-site proof](PLAN.md#the-exceptional-four-site-ring) also
covers all other states that might share the data of such a
family. Form the sums and differences of the two even sites and
of the two odd sites. The squared modulus of the even sum must
satisfy a monic polynomial of degree 32. For any fixed root there
are at most eight states unless two opposite entries alone are
nonzero in a specified cycle of these four combinations.

If a free relative phase is possible, the readings force *every*
compatible polygon either to retrace or to lie in a closed
half-plane through zero. This includes states with three nonzero
entries in the same cycle. So W=0 whenever defined on an infinite
list. A finite list can still hide a turn. For example
(1±i,4+2i,−1±i,−2i) gives W=1 or 0.

## Exact tests

Both implementations agreed on [980 cases](cases.csv) and
[155 controls](controls.csv), with no misses. The examples guided
the tests. No grid was scored before fixing the plan.

We checked every ordered block factorization through 60, every
shifted pair through 40, and the small examples. The scale column
is a common multiplier used to clear denominators. For block rows
branch 0 through 3 follows the four quadrants, then 4 through 7
follows 1, i, −1, −i. A blank winding indicates a singular edge.

On the four-site grid with x₀=1, 105,936 states had strictly
positive readings. Of these 85,879 were regular. Among the 120
states belonging to infinite lists, 108 were regular and all 108
had W=0. There were 24 examples with three nonzero entries in the
cycle. Across finite lists we found 2,070 distinct sets of readings
with two different regular winding magnitudes on the grid.

Run `python run.py 274` and
`python -B experiments/274-shifts/check.py --replay --details`.
The checks use polynomial identities for the two labelled spectra
and rational angle bounds for the winding comparisons. The
all-length conclusions use the proofs in [the plan](PLAN.md).
These statements concern static measurements and the specified
interpolation. Time evolution can supply additional information.
