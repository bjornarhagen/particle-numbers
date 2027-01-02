# Search a small grid, then change the clock

Experimental · [Single-score tests](RING_SCORES.md) · [Verifier](ring_grid.py) · [Control](ring_grid_controls.py)

Use one fixed placement (x,y) relative to a directed heavy. Reflect both offsets together with probability one half. Each of the three particles independently misses its site with probability e, moving one step either way fairly on a miss. Allow mixtures of e up to 1/2. Observe the final weight only at a rate-q exponential time.

We tested all 25 ordered offsets at five rates. For each, restrict the [two response cubics](RING_CUBIC.md) to the error interval. Score the three outcomes 4,3,2 as c,0,1. For each c the minimum of the four I coefficients minus the maximum of the four A coefficients bounds the separation. The bound is piecewise linear with breakpoints at crossings within either set of four. Check these and the endpoints. Keep positive maxima attained by the selected interior score and take the midpoint threshold. Use the [same four coefficients](RING_SCORES.md) for second moments without subdividing. Rank the resulting sufficient counts. This optimizes a particular separation bound, which need not minimize sample cost. It does not search negative or reversed scores.

| q | Accepted placements | Best retained offsets | Sufficient | Uniform necessary |
| ---: | ---: | --- | ---: | ---: |
| 1/10 | 8 | 2,3 | 14,714,777 | 17,942,419 |
| 1/5 | 8 | 2,3 | 11,544,666 | 14,487,059 |
| 1/2 | 6 | 2,3 | 20,172,114 | 20,509,134 |
| 1 | 0 | — | — | — |
| 2 | 0 | — | — | — |

Every listed comparison is for at most 1% error on either label. At the extra rate 3/4, keep the winning placement and recompute the score by the same rule. It gives 83,282,234 sufficient against 34,119,933 necessary for uniform placement. These inequalities overlap. The saving is **unproved** there. Lack of a positive certificate in this search never proves impossibility. Independent controls verify reflection and the uniform law under averaging.
