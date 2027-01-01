# Can a receiver tell when zero arrives?

**Experimental follow-up · 1 January 2027** · [Moving numbers](README.md) · [Checker](arrival.py) · [Previous observer](TWINS.md)

Suppose two numbers enter the multiplier at an unknown tick. We can observe four positions at each tick, starting while the system is at rest. Can we tell when to read them, even if both numbers are zero?

**Yes, for a single synchronized launch in the original input range.** Watch sites 360, 361, 439 and 368 in that order. Wait for the first movement. At that tick the four positions already identify both input pairs. The receiver uses no fitted table. It needs the known unit pulse already used for multiplication, a clean start and simultaneous samples on every tick.

## A signal that silence cannot imitate

Each input A or B has two integer cells, each between −2 and 2. The ordinary number is their sum. The convention here is to recover all four cells, even when several pairs represent the same number. The other operands enter separate parts of the [network](MATH.md).

The four sites start at rest. At the first tick after release they are still at zero. At the second tick their first arrivals, in units of 24 grid steps, are

    a =  A₀ − B₀ + 1
    b =  A₀ + B₀ − 1
    c = −A₁ + B₀ + 1
    d =  A₁ − B₁ + 1.

This follows from the [signed taps](verify.py) of the first multiplier. Eight copies at z and one at −2z contribute 8f(z)−f(2z) = 24z for f(z)=4z+z³. The taps for each cell use both signs. The other neighbors are still at rest. It suffices that the force limit cover twice the largest cell magnitude and the doubled unit. No assumption about saturation later in the run is necessary.

To read the factors, compute

    A₀ = (a+b)/2
    B₀ = (b−a)/2 + 1
    A₁ = B₀ + 1 − c
    B₁ = A₁ + 1 − d.

If all four readings were zero, the only possible launch would be A=(0,2), B=(1,3). The 3 lies outside the box. This is where the range enters the argument.

| Launch | Positions in grid steps | What the observer sees |
|---|---|---|
| No launch yet | 0, 0, 0, 0 | Wait |
| A=B=(0,0) | 24, −24, 24, 24 | Both inputs are zero |
| A=(0,2), B=(1,2) | 0, 0, 0, 24 | Only the last sensor moves |
| A=(0,2), B=(1,3) | 0, 0, 0, 0 | Missed if the range is widened |

With independent integer measurement errors of at most 11 grid steps, round each position to the nearest multiple of 24 before testing for movement. The same rule works. At error 12 the third row and silence can both give 0, 0, 0, 12. This error bound concerns the measurements alone.

## Why four, and when five?

Take the 16 distinct signed rows in the first negative bank of [paired sites](TWINS.md). Test only fixed selections from those rows at the first arrival. Require recovery of both ordered pairs and immediate distinction from silence. Among all 1,820 four-row choices, 892 have collisions, 864 are injective but can stay silent, and **64 meet both conditions** on the original box.

Here is a lower bound in this measurement class. Draw a graph with a vertex for each of the four cells. Each row connects an A cell to a B cell with coefficients ±1. In a connected component, homogeneous equations propagate a common value with signs. If the matrix lacks full rank, some component allows a free value. Taking that value to be one gives a nonzero kernel vector with entries 0 and ±1. Two launches in the box then agree. In particular three rows never suffice.

With four independent rows each component must have as many edges as vertices. Each has one cycle, possibly two parallel edges. Along an edge, a zero reading forces the next cell to equal ± the previous one plus a signed unit. A cycle of length k must reverse the sign on return, or the homogeneous problem would have a free variable. Thus twice each cycle value is a sum of k signed units. The graph is bipartite, so k is even. All cycle values are integers of magnitude at most k/2. A branch adds at most 4−k more. The largest possible magnitude is three.

Consequently **every** four-row choice either loses information or admits a silent launch in the box −3 through 3. Add site 362, whose first pulse is −A₀−B₀−1. It gives −2 on the unique silent launch of our four. These five now work on any integer box with adequate force range and measurement precision. The bound does not cover arbitrary sensors or a receiver that can wait for later motion.

## Costs and failure modes

- The unit reference supplies the distinction between zero and silence. Remove it and a zero launch gives no pulse here.
- The receiver must be armed before arrival, observe every tick and stop after one delivery. A late observer cannot assume its first nonzero reading is a first arrival. Silence never certifies that a launch will not happen later.
- The receiver computes the inverse with ordinary arithmetic. It gets no independent verification that all transmitters fired together. A reset or another job requires a separate protocol.

Run `python3 -B arrival.py` here with assertions and NumPy. The script checks all four-row selections, the grouped network at two force limits per box, extreme measurement errors, delayed starts and examples with the original simulator. The row design followed an exploratory observation that a different four-site observer could miss a valid launch. The range and silence claims above have separate written proofs.

See also [how a shifted copy supplies a time reference](PHASE.md) in a different model.
