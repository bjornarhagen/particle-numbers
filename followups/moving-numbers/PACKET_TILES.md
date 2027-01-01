# Exact finite boards and the price of an integer answer

Experimental · [Model](PACKET_SHEAR.md) · [Finite grids](GRID_PACKET.md) · [Positive counts](packet_tiles.py) · [Permutation checks](tile_period.py)

**A finite board can conserve every cell count up to permutation and compute exactly if the arithmetic also wraps around.** To read an ordinary signed integer, its possible range must fit the chosen board or an external promise must select the correct answer.

## A fully discrete rule

Use a square of side m with integer coordinates from 0 to m−1. Wrap all coordinates modulo m. A packet consists of m+1 unit tokens with repetitions allowed. Read the sum of their vertical coordinates modulo m. The blank has both coordinate sums zero modulo m.

A driver token at height v triggers v repetitions of one of the following permutations of the receiving board.

* Right adds one to every horizontal coordinate.
* Up adds one to every vertical coordinate.
* Shear adds each token's horizontal coordinate to its vertical coordinate.

Thus each elementary step is invertible. For a fixed driver even the combined two-board map is reversible by undoing the permutations in reverse order. The driver remains present. No negative masses are needed. The driver is processed token by token, with no need to sum its coordinates first.

## Which number system?

Let U,P be the two coordinate sums modulo m. Right changes U by m+1, equivalent to one. Up does the same to P. Shear adds U to P. Each permutation repeated m times returns every site to itself. A driver's total number of steps is equivalent to P of the driver. Two up encounters add and right followed by shear multiplies. An answer can drive later operations directly. This holds for composite board sizes as well as prime sizes.

With exactly m tokens instead, every up step would add zero to P. The count m+1 is a calibration, and any positive count equivalent to one works. For real-valued motion the earlier unit-mass condition played a similar role.

For side five, 2×3 reads one. For side nineteen, all input pairs from −3 through 3 have ordinary products between −9 and 9. Centering the output in that interval recovers them exactly. A known bound on the **final** result suffices even if intermediate values wrap, because both operations respect congruence.

## Accounting

We checked 780 pairs including different spellings, all three permutations on every site for sides 2 through 13, a chained product of the sum and product, and 49 centered integer products. A direct implementation may need (m+1)(m−1) collective steps for one encounter. A simpler ordinary program works entirely with the two sums. Token height controls repetition here. This discrete instruction is a different input law from continuous rotations with a fixed linear observation.
