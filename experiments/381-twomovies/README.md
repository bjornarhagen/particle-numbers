# 381 · Two short movies can miss a permanent turn

**One launch leaves zero turns. The other leaves
one counterclockwise turn.** From time 7π onward
both counts are permanent. Yet even two perfect
early movies give only a 50% chance of choosing
the right count if each draws on at most half a
block of the launch and the origin is hidden.

These are the two launches in [case 3 of
378](../378-screenwaves/). Start with every arrow
pointing right on a ring of length 8π. Divide the
ring into 72 blocks, each of width H=π/9. Give
every arrow a downward velocity of 4. In the
middle half of each marked block add an upward
pulse, peaking at 32. Moving the 36 marks
changes the outcome while preserving the total
energy, the mean push and every two-block count.

| Launch | Turns at 7π | Energy at most | Error norm Y at most |
| --- | ---: | ---: | ---: |
| C | 0 | .050977 | 1.10 × 10⁻¹⁰ |
| D | +1 | .786733 | .86 × 10⁻¹⁰ |

The [bounds](decisions.csv) are rounded up here.
All ten [forecasts for the waves](PLAN.md#predictions)
passed. The sole miss was how wide **one** movie
must be to beat chance.

## What the movies reveal

Choose C or D by a fair coin. Start at a uniformly
random hidden position on the ring. The observer
can choose offsets from there, even after seeing
earlier answers. Write s for the maximum width of
each launch interval in blocks. An observer may
read the exact velocity throughout an interval.
That also covers any movie determined by those
data. For example a view of width sH/2 for the
first sH/4 units of time fits because the wave
travels at speed one.

| Number of intervals | Best chance of naming the permanent count |
| ---: | --- |
| 1 | 1/2 through s=3½, then 1/2+(s−3½)/12 through s=4½ |
| 2 | 1/2 through s=½, strictly better above ½ |
| 3 | 1/2+(½+s)/12 for 0≤s≤½ |

**Three point readings** already score 13/24.
Take three half-block intervals instead and the
score reaches 7/12. In either case use the fixed
offsets 0, 2H and 25H. Count how many times the
velocity rises above −4. An odd number favors D.

Here is why these scores are optimal. Up to width
½, an interval meets at most one possible pulse
interior. Even given the position within the
block, each look needs only one bit. The counts
for every pair of bits agree across C and D at
every spacing. For three bits the biggest
difference in a particular answer is 3 out of 72
starts. At the stated offsets D has three extra
starts with all three marked. Equal pair counts
force the differences to alternate with parity.
Even an adaptive rule has at most eight possible
bit histories, each with a probability difference
of at most 3/72. This limits its gain over chance
to 8·3/(4·72)=1/12. The first look can reach a
possible pulse only a fraction ½+s of the time.
Otherwise just two useful looks remain. The fixed
offsets attain both bounds.

**Two wider intervals** can use a different triple.
Take width (½+e)H for 0<e≤½ and separate the
intervals by 8H. Look for velocity above −4 at
both ends of the first and the left end of the
second. The two ends of the first can see
neighboring pulses a fraction e of the time.
At offsets 0, 1 and 8 blocks, C has two extra
all-marked starts. Choosing C on this event and
D otherwise scores 1/2+e/72. This gives a strict
gain for every allowed width above ½ by taking e
small enough. It proves the boundary without
claiming the best score above it.

## Why the first unequal word has five bits

We expected three consecutive blocks to suffice.
The following count after scoring explains why
even four fail. Number positions from zero and
wrap indices around. The common 24-bit seed is

    b = 011101001101100100000111.

For each marked k put marks at 3k plus 0, 1 and
17 in C, and at 3k minus those offsets in D.
Up to moving the starting point, both lists
are made of triples

    b[k], b[k], b[k+u]      with u=−5 for C and u=6 for D.

For D start the triple at 3k−1. The change
between the lists exchanges u and 1−u.

Write P(r) for the number of seed starts where
positions 0 and r are marked. Let T(r) also
require position 1. Only six starts have the
first two marked, at k=1, 2, 8, 11, 21 and 22.
Counting which of these have b[k+r]=1 gives

| r | −6 | −5 | −4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| T(r) | 3 | 2 | 2 | 2 | 2 | 4 |

For a four-block window write x=b[k], y=b[k+u],
z=b[k+1] and w=b[k+1+u]. Its three possible
alignments are xxyz, xyzz and yzzw. This gives
the following counts over all 72 starts.

| Positions required to be marked | Count |
| --- | --- |
| 012 or 123, each | P(u)+T(u)+P(1−u) |
| 013 or 023, each | P(1)+T(u)+T(1−u) |
| 0123 | 2T(u)+T(1−u) |

Since T(−5)=T(6), every entry agrees. The
one- and two-position counts already agree.
Subtract starts with unwanted extra marks to
get the count for any exact word. Thus the
histograms through length four agree.

A fifth block lets us require marks at positions
0, 2 and 4. The three alignments give a total
of T(u)+T(u+1)+T(u−1), **7 for C and 8 for D**.
An exact word that differs is `00010`, with
two extra starts in C. This is word 2 in the
[decision table](decisions.csv).

The gap from the end of one possible pulse to
the start of the fifth is 3½ blocks. At width
3½+e for 0≤e≤1, a fraction e of starts see
parts of five possible pulses, the rest four.
In a nonblank interval, the velocity and slope
direction on a pulse reveal the position within
the block. This lets the observer read every
visible bit. For a blank use the decision for
five zeros. It costs nothing if the actual
word had four bits since both counts agree.
Choosing the more common launch for each
five-bit word scores 7/12 on the five-bit
part. This proves the interpolation in the
table and explains why a single movie of
width 4½ matches three of width ½.

## Why the turns persist

The [continuum proof](PLAN.md#continuum-verification)
checks the wave equation between samples. The
[trial program](trial.cpp) proposes polynomials
on 290,880 cells following the wave fronts.
The [verifier](certify.cpp) checks the launch,
joins and equation on every cell. It bounds
the accumulated error in the arrows, speeds
and spatial derivatives. At 7π it encloses each
short piece of the true curve and the straight
segment between its proposed endpoints in a
disk missing zero. So the polygon and wave
have the same number of turns.

Changing the count would require hitting zero,
which [costs more than .939](../156-persist/PLAN.md#a-radial-barrier-on-the-shorter-ring)
on this ring. Both energy bounds are already
lower. Damping can only reduce the energy.
This includes the reading at time 24 and
leaves earlier changes open.

Both setups reconstruct the masks, compare
them with the [saved pair](../378-screenwaves/masks.csv)
and check 36 marks each, with no shift or
reflected shift between them. The verifier
discards the old 351 format marker before
loading either mask. It tests rejection of
that marker as launch data, swapped masks and
a changed bit. It also checks wrapped indices,
polynomial degrees and pulse quarters.

The alternate full replay checked all 290,880
cells again. Every saved field matched, including
both decisions. The [1,010 layers](layers.csv) record
the maxima and error propagation. The [42,048
final rows](endpoint.csv) retain the terminal
polynomials and vertices. Divide fields ending
in 128 by 2¹²⁸. Labels 1 and 2 mean C and D.

## How to check

From the project root use standard Python with
assertions enabled. The quick check takes the
raw maxima, joins and final traces as given.

    python -B experiments/381-twomovies/check.py --details

For a fresh stream run `python run.py 381`.
In its separate build, run
`python -B check.py --replay --details`.
The runner stages these dependencies.

| Source | Local names in the build |
| --- | --- |
| [349](../349-diamonds/) | `solver.hpp`, `diamonds.py` |
| [351](../351-pulses/) | `trial.cpp` → `trial351.cpp`, `certify.cpp` → `certify351.cpp`, `pulses.py` → `pulses351.py`, `check.py` → `audit351.py` |
| [378](../378-screenwaves/) | `masks.csv` → `masks378.csv` |

To replay against the saved originals, run this
from an empty writable scratch folder. Replace
the path with the checkout location. The scripts
can read the original sibling sources there.

    python -B /path/to/particle-numbers/experiments/381-twomovies/check.py --replay --details

Each full pass needs a C++17 compiler with
signed and unsigned 128-bit integers and
arithmetic right shifts. Set `CXX` to select
the executable. Allow two CPUs and time to
stream about 11–15 GB through a local pipe.
The [driver](twomovies.py) reserves the names
`particle-numbers-381-twomovies-trial` and
`particle-numbers-381-twomovies-certify` in
the working folder and removes its binaries
on exit. It keeps no raw stream.

The [replay](check.py) uses independent
constant enclosures, alternate products,
reversed matrix sums, power integrals and a
second winding calculation. It shares the
trial solver and most verifier code and
compares every retained field.
