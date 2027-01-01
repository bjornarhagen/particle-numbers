# A single reader for three unknown carriers

Experimental · [Pairwise test](CARRIER_PAIRS.md) · [Median code](median_view.py) · [Cell checks](median_cells.py) · [Finite pulses](MEDIAN_WINDOW.md)

**One fixed rule can recover ordinary multiplication across a family of carriers that defeats every fixed linear reading of the whole profile.** The rule takes three samples, rescales two and returns the middle value. The wave supplies the product. Selecting the middle value handles a change in how the wave arrives.

## A minimal family

Divide s in [0,1] into three equal cells. In each cell put a compressed copy of the [signed carrier](SIMPLE_ZERO.md), multiplying its height by the corresponding entry below. This function and its derivative vanish at the ends. Its accumulated area vanishes both at the center and at the end of a cell.

| Carrier | Left | Middle | Right |
|---|---:|---:|---:|
| A | 1 | 1/2 | 1 |
| B | 1 | 1 | 1/2 |
| C | 2/3 | 1/2 | 1/2 |

Read the normalized mixed velocity at the three cell centers. The samples equal the corresponding row times the product P of the two signed areas. Take the median of the left sample, twice the middle sample and twice the right sample. In each row two of those three numbers equal P, including when P is negative or zero.

With a maximum sample error η the reported product changes by at most 2η. The median lies between any two values that bracket the pair of reliable readings, regardless of the third entry. In particular the rule is Lipschitz with constant two.

## Why linear observation cannot match it

An exact bounded linear functional on the whole profile must take each carrier itself to one. This follows by analytic continuation to separation zero in the [pairwise proof](CARRIER_PAIRS.md). But A+B=3C as functions, which would imply 2=3. Even a nonlinear reader differentiable at silence in the norm of the profile would fail. Along each realizable ray its derivative would have to give the exact linear answer. The median is allowed precisely because it can change which observation it uses at a tie.

For any two carriers a fixed linear reader exists. The pairwise result shows that at least three are needed for this separation between Lipschitz and linear recovery. The gain two is also sharp. A common functional for the pair A,C has to send A−2C to −1, and that function has maximum magnitude 1/2.

## A simpler fault tolerance example

Another family allows any one cell to have an unknown multiplier of magnitude at most one. The other two have height one. The raw median now has gain one, which is optimal. This family includes the rows (1,1,0), (1,0,1), (0,1,1) and (1,1,1). The first three add to twice the last, again excluding a common bounded linear reader.

This is ordinary majority voting by redundant measurements. We supplied the repeated central crossings. The point of the example is that a nonlinear reading can be necessary even when all the candidate carriers are known in advance and the entire mixed profile is available. It does not show that a median is spontaneously implemented by the string.
