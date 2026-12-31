# What survives multiplication by zero?

**Experimental follow-up · 1 January 2027**

[Moving numbers](README.md) · [Clocked rule](MATH.md) · [Background](../../SOURCES.md#observing-a-clocked-network)

Take four pairs A, B, C and D. Form (A ∗ B + C) ∗ D, where ∗ is two-cell cyclic convolution. In the original six-tick circuit, set D to (0, 0). Both answer cells now read zero. Can we tell what A was by looking somewhere else at tick six?

**Three fixed sites inside the calculation suffice on the tested integer box.** Two never suffice if we exclude the launch layer and allow one exact position per site at that tick. The sites that work belong to the first multiplication. The final answer itself contains none of the information needed to distinguish A.

## What counts as a measurement?

Fix the published bounded rule, a grid of 24 units per original unit, extension limit 20 and both references one. Let all six components of A, B and C independently range over −2, −1, 0, 1, 2. An observer gets no B or C values. It must return A for every one of the 15,625 launches. If two different A's produce the same observation even with different B or C, the observer fails.

| Positions at tick six, zero-based | What they reveal |
|---|---|
| 8 and 44 | Disconnected copies that coast at their starting speeds. Divide by 144 to recover the cells. |
| 0 and 36 | Two connected launch sites suffice by a finite lookup. |
| 392 and 460 | The earlier candidate. Every one of 377 distinct readings is ambiguous when the other inputs are unknown. |
| 360, 361 and 436 | Three initially resting sites. Each of 353 distinct triples identifies just one A. |

The graph contains 90 isolated sites. The last two rows exclude all 360 launch sites. The three-site result concerns individual position measurements. It does not rule out other instruments, observations during launch or a linear combination of many sensors.

For the earlier candidate, fixing B and C before decoding changes the task. Of 625 fixed settings, 400 distinguish all 25 choices of A. Another 100 give 13 classes, 100 give 11 and 25 give just one. A fresh lookup for each setting hides the need to know which setting was used.

## Why the earlier layer matters

Exchange A and B. This just relabels vertices of the network. In each first product, exchange the two indices in each term and the corresponding signs. The reference sign, which is a product of those signs, stays the same. The [checker](observers.py) constructs an explicit permutation, verifies every neighbor list, and checks that every site in layer three and beyond is fixed. This permutation moves 192 sites. The update uses the same law on every link, so permuting the inputs permutes the trajectory in exactly the same way at every tick.

Consequently **even a complete movie of layers three onward cannot tell which of two different factors entered first**. This argument applies beyond the finite table. The three sites that work are in layer two, before that distinction disappears from the later layers.

At tick two, divide their positions by 24 and call the results p, q and r. Reading their incoming links gives

    p = A₀ − B₀ + 1
    q = A₀ + B₀ − 1
    r = A₁ − B₀ + 1

Hence A₀ = (p+q)/2 and A₁ = A₀+r−p. At tick six, the relationships are less direct. On this box, a single table with 38 entries maps each late reading to its own earlier pulse after reversing the sign convention for the middle site. The program constructs that table from the runs. It is a fitted lookup with full coverage of the specified box.

## Why two sites fail

The simulation merges sites with the same launch description and identical counts of neighbors in each group. These counts are checked before use. By induction, sites in a group have equal positions and increments at every tick. This leaves 352 groups. Ten ungrouped runs check both snapshots at all sites.

For the lower bound it is enough to fix C at zero. On those 625 rows, remove duplicate and sign-reversed observation columns, since they make exactly the same distinctions. This leaves 81 candidate columns outside the launch layer. All 3,240 pairs admit a collision between different A's. Duplicating a column cannot improve a reading.

## How precise must the observer be?

For each two triples with distinct A, find their largest coordinate difference. The least such distance is 564 integer grid units. A nearest-table decoder using that distance tolerates an arbitrary error of up to **281 grid units per position**. At 282 there is a common midpoint for two different labels. This is a sharp guarantee for independent integer errors on the final triple. It is not a tolerance for the starting positions or the clock.

This extra tolerance comes from decoding the three readings jointly. An individual signed table has entries just two grid units apart. The digital cost matters. Simply storing one of 25 inputs needs five bits. The fixed observer has no demonstrated advantage in memory or speed.

## Can one table work without knowing the time or force limit?

After selecting the sites, we combined ticks 2 through 6 and limits 18, 19, 20, 21, 22 and 24. Across 468,750 observations the 6,425 distinct triples each correspond to one A. The observer can look up A without knowing the tick or which of those six limits was used. The test asks about memory of A. Some limits already fail the earlier arithmetic guarantee.

Freeze that combined table. Now try limits 17, 23 and 25. It recognized 17,625, 19,700 and 19,525 of 78,125 observations respectively. It returned no wrong labels and rejected the rest as unknown. Each count includes tick two, where all 15,625 cases are easy to read. This is poor transfer beyond the calibration set. The separate table built only at tick six with limit 20 also rejected all 600 cases tried with a component of A at ±3.

## Two separate changes to the device

These experiments use different layouts or controls. Their guarantees do not combine automatically with the observer result.

### Can the input supply a unit?

The [unit pulse experiment](unit.py) starts with no separate reference launches. It chooses an operand whose first cell exceeds its second, or whose cells are both zero. This convention supplies orientation. Its sum can be positive, negative or zero. For a gap d from 1 to 4, the first group makes 20d−d³ grid units. Four layers sending three copies of the rounded link impulse into the next stage, followed by one final impulse, give +1 grid unit. Repeating it 24 times fills the usual unit signal.

In one version an intermediate pair (4,1) at tick 11 supplied its own unit at tick 18 for the next multiplication at tick 20. The gap was three. A gap of five makes the first value negative and reverses the next product in the control. A nonzero pair with equal cells cannot supply the required sign. The preparation still supplies a direction, the circuit design and a rounding rule.

### Can the same sites run twice?

The [two-job experiment](echo.py) uses the bounded graph with extra controls. Store two consecutive positions at each site. After reading the first answer at step six, exchange these positions everywhere. Five more ordinary steps bring every work site back to two zeros. To see why, call the original update F and the exchange E. The two-snapshot recurrence gives EFE = F⁻¹. Hence F⁵EF⁶ = EF. For starting state (−v,0) the result is (v,0). The next launch would reverse the first one, including both references.

A second control reloads the source sites. Sixteen disconnected positions hold the next job. Another isolated site triggers the controls. The first answer was (6,4) at step 6 and the next was (40,40) at step 17. All 2,344 entries returned to their initial values at step 22. This uses a global exchange, storage, routing and a clock condition. It does not happen spontaneously under the original link forces. Moving the clock by one grid unit breaks the trigger.

## Replay

Run from the project root with Python 3.12 and assertions enabled. The first two commands use NumPy 2.3.5. The last two use the standard library. The scripts only print results.

```sh
python3 -B followups/moving-numbers/observers.py
python3 -B followups/moving-numbers/transfer.py
python3 -B followups/moving-numbers/unit.py
python3 -B followups/moving-numbers/echo.py
```

[observers.py](observers.py) checks the graph, symmetry, lower bound, complete finite table and error margin. [transfer.py](transfer.py) changes the observation time, force limit, reference and input range. These are internal checks of an AI-assisted construction. The site selection and calibration were exploratory. There is no hardware test or claim of priority.
