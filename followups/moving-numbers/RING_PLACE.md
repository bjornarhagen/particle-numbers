# Changing the launch can amplify or erase the light signal

Experimental · [Uniform controls and bound](RING_STOP.md) · [Verifier](ring_place.py) · [Control](ring_place_check.py)

Use one unknown light (I or A), one supplied I and one heavy. Everything still weighs four. The heavy starts at zero, the unknown at x and the supplied light at y on five sites. Hop and contact rates are one. Only the final weight at an independent exponential stop is read. With a known clockwise heavy, preparing the unknown at zero and the supplied I one step ahead increases the gap between the two probabilities of a second loss by a factor of about 34 at q=1/5. But this placement becomes worse than uniform if the orientation is hidden and symmetrized.

| Initial placement | Difference in chance of two losses, I minus A | Necessary trials at 1% errors |
| --- | ---: | ---: |
| Independent uniform | +0.00039209 | 4,309,014 |
| All together | −0.00051530 | 3,067,664 |
| (0,1), direction known | +0.01340207 | 4,094 |
| (0,−1), direction known | −0.01351647 | 3,805 |
| (0,±1), fair reflection | −0.00005720 | 218,705,986 |
| ±(1,2), fair reflection | +0.00278138 | 81,267 |

Fair reflection chooses one sign for **both offsets together**, independently each trial, and discards that choice. It needs no direction measurement. The change of sign between ahead and behind is real. The nearly opposite effects mostly cancel in the mirrored nearest-site design. A first encounter with A can reverse the heavy. That changes the likelihood of reaching the supplied light before the clock stops.

The program evaluates all 25 placements for the fully directed heavy at q=1/5 and 1/2, with and without reflection. The lowest necessary counts in the symmetric grid occur at ±(1,2) for both settings. The controls average all placements back to the uniform-start law. These are selected exact comparisons within a specified grid. A smaller necessary count alone does not establish that fewer trials will suffice.
