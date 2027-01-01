# Can one moving number feed the next calculation?

**Ongoing experiment · 31 December 2026**

[Overview](../../README.md) · [Arithmetic and limits](MATH.md) · [Related work](../../SOURCES.md#moving-numbers)

Suppose one is a pair of numbers whose sum is one. I can write it as (1, 0), (0, 1) or even (2, −1). If I multiply by three, add two and multiply by two, do I always get ten? Does the result remember which one I started with?

In this designed example, **yes to both**. The pairs below come from the positions of moving sites. The same connections are used in every row.

| Start | After ×3, tick 3 | After +2, tick 4 | After ×2, tick 6 | Add the final cells | Subtract them |
|---|---|---|---|---:|---:|
| (1, 0) | (2, 1) | (3, 2) | (6, 4) | 10 | 2 |
| (0, 1) | (1, 2) | (2, 3) | (4, 6) | 10 | −2 |
| (2, −1) | (3, 0) | (4, 1) | (8, 2) | 10 | 6 |

Three enters as (2, 1). The two being added is (1, 1). The two in the final multiplication is (2, 0). The difference between those two representations matters. Try changing the last pair to (1, 1). Every answer becomes (5, 5). This alternative view can lose information too.

**Can we run again?** [Repeating a launch](REPEAT.md) tests what stays hidden. A [different adder](STREAM.md) gives one sum per tick but cannot directly drive a resting copy.

**Can an answer travel?** An [extra reader](TAP.md) preserves the old readings. A [bit product](PRODUCT.md) and a [path with driven endpoints](ROUTING.md) show the work needed to transmit a stream.

**What can move freely?** A [pulse collision](COLLISION.md) gives arithmetic on bits. A [change of coordinates](TRAINS.md) predicts an entire train. [Gap measurements](GAPS.md) allow denser collisions.

**Can both operations use the same run?** Start with [one central link](METER.md), then explore [coefficients](POLYNOMIAL.md), [two arithmetic readings](READERS.md) and [timing faults](TIMING.md).

**How much must we observe?** The [two-site experiment](APERTURE.md) trades the distance between measured sites against the input range.

**Where does the result stay?** [Probes](PROBES.md) keep it in their velocity differences. A [global motion balance](MOTION.md) explains how a linear control can still give a product.

**Can the recorded value interact?** A [moving sum](STRING.md) feeds a [third input](HANDOFF.md). [Markers](BANDS.md) allow two readings. [Time refinement](MECHANICS.md) tests the physical interpretation.

**Can the two inputs themselves be answers?** [A common format](RECORDS.md) supports [successive multiplications](REUSE.md). [Force choices](FORCE.md) asks why the cubic appears.

**Why this way of reading?** [Identical samples](SAMPLING.md) can conceal different motion. [Wave overlap](OVERLAP.md) leads to the [grouping test](GROUPING.md), with controls for [blur](BLUR.md) and [physical range](RANGE.md). Two [reciprocal detectors](RECORDER.md) test the mechanics.

**Can we carry a result into more than one step?** [Coupled strings](TRAVELLING.md) have a [resolution cost](RESOLUTION.md). [Rotations](POLARIZATION.md) need [space for a zero](ZERO.md). [One fixed ratio](RATIO.md) gives mixed operations, with limits set by [scaling](UNITS.md) and [errors at each step](NOISE.md).

**Can two waves suffice?** [Exchange the inputs](SWAP.md) and change only how fast the receiver travels. At rest the whole record agrees. In motion a continuous reading that always agrees is restricted to signed area.

**What does a moving zero leave behind?** Compare [balanced waves](BALANCED.md), [exact cancellation](CURRENTS.md), [signed spin streams](SPINS.md) and [a probe that remembers a turn](LOOPS.md).

**What is left in a small correction?** The [two-pulse response](MOMENTS.md) can carry [three polynomial coefficients](TRIPLES.md). Compare the [precision bound](SIXTH.md) with [numerical failures](INTEGRAL.md).

**How small can the receiver be?** Start with [a wrong answer](POSITION.md), add [a level section](PLATEAU.md), then try [four locations](FOUR.md). A [lower bound](SENSOR_RANK.md) depends on the allowed readout. [Which parts can be forgotten?](FORGET.md) [Can the next stage use a direct copy?](COPY.md)

**What information survives?** Compare [a common origin](ORIGIN.md), [a lost shape](DEFORMATION.md) and [the measurement cost](COMPARISON.md). Changing [input spacing](SENDER_GAP.md) and [sensor positions](ALIGNMENT.md) gives different errors. Another model has [a restoring probe](RESTORATION.md) with [nested measurements](NESTED.md).

**Can one point show ordinary multiplication?** The [whole list of moments](RELATIVE_SERIES.md) gives [several scalar readings](FULL_READING.md). Compare [an unstable measurement](ORDINARY_GAIN.md) with [a different carrier](SIMPLE_ZERO.md) and [five finite coefficients](FIVE_WORDS.md).

**Can stability pick the reading?** A [gain test](STABLE_CHOICE.md) selects ordinary multiplication on the ideal response. Compare [small hidden differences](QUIET_VIEWS.md), [finite interpolation](VIEW_SAMPLES.md), [uncertain carriers](MEDIAN.md) and [a false zero](APERTURE_COLLISION.md).

**When should we read?** A [first movement test](ARRIVAL.md) handles delayed launches in the multiplier. In the grid comparison, [four alternating readings](PHASE.md) use a prepared offset to recover the phase.

**Earlier experiments · 1 January 2027.** [Two measurements that cancel a shared input](TWINS.md) give a reader without a fitted table. [A moving point on a grid](CIRCLES.md) separates predicting a sequence from recovering a sum.

**Update · 1 January 2027.** When the other inputs vary, every reading of the earlier two-site observer becomes ambiguous. [Three different sites](OBSERVERS.md) recover the first input across a stated finite range. That follow-up also tests reuse and the origin of the unit pulse.

## What moves?

All 1,172 sites start at zero. Only the inputs and two copies of a reference receive an initial push. Each of 10,856 links pushes its two endpoints in opposite directions. Every tick uses one snapshot of all positions. No site asks which operation is in progress.

A number travels as a pattern of signed movements. The next group of sites responds to those movements directly. There is no measurement and relaunch between operations. The same arrangement of 36 sites represents each cell at every stage. This costs far more than calculating with two ordinary registers.

The timing is important. Each pulse works on its first arrival at a fresh group of sites. All inputs, delays and operations are prepared before the run. There is no way here to store the result indefinitely or plug a new operation into the moving system after release.

## What went wrong?

At tick six the unbounded model gives the right answer while a distant site's absolute position exceeds 10¹³³. An observer who looked only at the result would miss that failure.

The [bounded version](bounded.py) limits the force of each link. It uses integer units and preserves every intended first arrival for this six-tick circuit with input cells from −2 through 2 and unit references. There is a price for changing the settings. With (2, 2) in all four inputs, changing the extension limit from 20 to 19 changes the final pair from (40, 40) to (0, 0).

## Try it

Use Python 3.12 with assertions enabled. From the project root, run

```sh
python3 -B followups/moving-numbers/verify.py
python3 -B followups/moving-numbers/audit.py
python3 -B followups/moving-numbers/bounded.py
```

* [verify.py](verify.py) updates all the moving sites and checks their first arrivals against a shorter calculation. Look for the line `cells 6 4 sum 10 difference 2`.
* [audit.py](audit.py) compares both cells at each stage with direct arithmetic. It permutes the sites, changes the reference, removes a link and changes the clock.
* [bounded.py](bounded.py) follows all sites for 40 launches, checks momentum and tests three settings that fail. Its reported positions use 24 integer units per original unit.

These are internal checks of a discrete mathematical model. Its familiar arithmetic comes from deliberate choices of wiring, clock, input patterns and reference pulses. The [derivation](MATH.md) separates what the designer supplies from what the movement does. This AI-assisted work is in progress. It has no external validation or claim of new physics.

## Does the motion forget when the answer does?

**Experimental follow-up.** Run `python3 -B followups/moving-numbers/reverse.py` from the project root. The [reversal test](reverse.py) uses the bounded integer update. Write I(x) for the vector of rounded, capped impulses at position x. Given consecutive snapshots y and z, the previous position is 2y + I(y) − z. The rule recomputes the impulse. There is no need to undo rounding. This requires exact arithmetic on both complete snapshots and access to the update rule.

Fix B=(2,1), C=(1,1) and D=(0,0) in (A*B+C)*D. Every output is zero. All 25 choices of A with both components from −2 to 2 can still be recovered from the last two snapshots. Keeping just the output sites fails. Saving a copy of the answer before reversing uses an extra register, as in [Bennett's reversible computation procedure](https://www.cs.princeton.edu/courses/archive/fall06/cos576/papers/bennett73.html). Running backward is an external operation here.

In an exploratory search at tick six, the best single site gave 23 different position readings. Two sites together, numbered 392 and 460 from zero in this program, distinguished all 25 inputs. Keep the sites fixed and change B to (1,1). Only 13 readings remain. For B=(0,0) just one remains. This is a finite lookup using exact positions. The pair was selected after seeing the data.
