# 378 · Can two short movies hide a turn in just 72 blocks?

**Two cameras cannot tell the launches
apart.** In four pairs, the wave simulations
also agree that one launch has no turn and
the other has one at time 7π. The camera
limit is exact. The turn counts here are
numerical and leave permanence open.

The [earlier proof](../358-pairs/) that two
short movies can miss a permanent difference
used more than 10³⁶ blocks. Here we keep the
same ring length 8π and divide it into just
72 blocks. That makes each camera's field of
view much wider.

## The first choice for a closer check

Case 3 came first by the [planned rule](PLAN.md#decide-what-to-refine-before-scoring).
Mark 36 blocks using the first pair of
[masks](masks.csv), C and D. The ones are
the marks. All arrows start at one. Push
each sideways at velocity −4, adding a
smooth pulse of height 32 in the middle
half of each marked block. The pulse peaks
at velocity +28 and the average velocity
in a marked block is +4.

The two launches have the same initial
energy, the same distribution of velocities
and the same power in every spatial frequency.
At 7π both numerical methods give **0 turns
for C and +1 for D**. Here is the finer
calculation with 64 steps per block in
space. Distance means the closest approach
to zero anywhere along the polygon joining
the arrow tips.

| Launch | Turns | Distance | Estimated energy | Largest difference between methods |
| --- | ---: | ---: | ---: | ---: |
| C | 0 | .98794 | .05093 | .000708 |
| D | +1 | .95603 | .78632 | .000425 |

Distance and energy use the method that
follows the traveling signals. The other
method [subtracts the known transport](PLAN.md#search-at-the-same-physical-time-on-every-grid)
and follows the remainder on fixed nodes.
The last column compares their arrows
directly, without aligning the waves.

To prove permanence we would need a bound
on the error in the continuous equation.
For instance, energy below .939 would keep
the continuous wave from reaching zero and
changing its count, as in [351](../351-pulses/).
The energy estimate here can miss rapid motion.

## What a third camera adds

Choose C or D with equal probability. Start
at a hidden uniform position on the ring.
For each look choose an offset from there.
All signals feeding that movie must start
within an interval of width π/18. A camera
can, for example, watch a region π/36 wide
for time π/72. We also allow observing the
launch velocity across the full interval.

Such an interval can see a pulse only in
the block containing its center. At every
spacing, all four combinations of two
marks or blanks occur equally often under C
and D. Even choosing the second offset
after watching the first movie gives at
best **50%** correct.

For case 3 take three launch intervals and
place the second and third centers **2 and
25 blocks** past the first. Report a mark
if a pulse enters the interval. This reads
the center block except on a set of starting
positions of probability zero.

Three marks occur at three more starting
blocks under D than under C. Changing any
one bit reverses that difference, since the
other two alone give equal counts. So guess
D after an odd number of marks and C after
an even number. This achieves **7/12**,
about 58.33%. Even a camera that chooses
both later settings after seeing the earlier
movies [cannot do better](PLAN.md#a-sharp-adaptive-bound).
With three point readings at launch the
best score falls to **13/24**. Half the time
the first point lies outside the pulse area.

All twelve mask pairs avoided equality under
shifting or reflection. The best three-movie
scores range from 7/12 to 2/3. That upper
score occurs for pair 9, with offsets of 7
and 47 blocks.

## Which predictions held?

Seven of the [48 cases](screen.csv) reached
the top tier on the two coarse grids. We
kept the first four in case order. All four
retained both signed windings across both
methods and both finer grids. In each row
the starting velocity away from pulses is
−a and the pulse adds up to 8a.

| Case | Mask pair | a | Turns for C | Turns for D |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 1 | 4 | 0 | +1 |
| 7 | 2 | 4 | +1 | 0 |
| 8 | 2 | 3 | 0 | −1 |
| 15 | 4 | 4 | 0 | −1 |

Every [refined run](refine.csv) passed its
distance and energy tests, including the
separate control with known counts 0 and −1.
For each selected launch, doubling the
resolution of the second method brought it
closer to the first method's fine result.

**One forecast missed.** Case 1 used the
same masks as case 3 with a stronger push,
a=6. We expected 0 and −1 at 16 steps per
block and saw two zeros. In fact at that
resolution every case with a=5 or 6 gave
two zeros. The proof for the much larger
patterns in 358 gives no such prediction at
72 blocks.

## Reproduce

Run these commands from the project root.
The first writes fresh tables under `build/`.
The second checks the saved originals.

```sh
python run.py 378
python -B experiments/378-screenwaves/check.py --details
```

The [driver](screenwaves.py) builds the
[C++17 solver](waves.cpp) with `CXX` or
`c++`. The [checker](check.py) uses NumPy.
They agreed on all twelve mask pairs, 192
coarse and 40 refined measurements, including
the forecast miss. The masks and scores use
exact comparisons. Wave diagnostics use
double precision with absolute tolerance
10⁻⁶ for comparing the programs. That
tolerance measures agreement between codes.
It gives no error bound for the continuous
wave.
