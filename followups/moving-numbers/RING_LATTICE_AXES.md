# On three axes the missing rule matters

Experimental lattice control · [Square case](RING_LATTICE_STATE.md) · [Verifier](ring_lattice_axes.py) · [Control](ring_lattice_axes_check.py)

A pair meeting head-on can leave along a uniformly chosen axis. On a cubic grid, what happens when three or four particles share a site? **Two answers agree exactly on the square and disagree on the cube.** One needs 62 local predictive states, the other 54.

Use a Boolean channel for each direction on each of d axes, streaming one cell per step, with independent local random choices. The [three-dimensional proposal](https://x.com/matterasmachine/status/2138356982343958847) motivated the choice for an isolated pair. We used a saved description and chose two explicit ways to handle additional arrivals. Neither is asserted to be the author's implementation.

* **Pair only.** If there are exactly two opposed arrivals, redistribute the pair uniformly over the axes. Otherwise leave the state unchanged.
* **Redistribute all.** Choose uniformly among all local configurations with the same particle count and the same vector of signed directional counts.

On the square both rules agree with the half-turn model. On the cube consider one eastward particle plus either a north–south pair or an up–down pair. The same three particles in number carry the same total momentum. The first rule sends them to different neighbors. The second assigns the two configurations equal chances in both cases. A four-particle example uses any two complete pairs.

## How much must each cell retain?

As in the square example, count outgoing laws. When other cells are empty, the next density field reveals the outgoing bits in separate neighboring sites. Thus any difference of laws matters for some preparation. Conversely the law in each cell suffices to stream the next state independently given the current grid.

| Axes | Detailed configurations | Pair only | Redistribute all |
| ---: | ---: | ---: | ---: |
| 2 | 16 | 15 | 15 |
| 3 | 64 | 62 | 54 |
| 4 | 256 | 253 | 189 |
| 5 | 1,024 | 1,020 | 648 |

The pair-only rule merges d inputs into one law and leaves everything else distinct, giving 4ᵈ−d+1. For redistribution, each signed axis count is −1, 0 or 1. If j axes have zero signed count, the total particle count tells us how many of these j carry complete pairs. This gives j+1 choices. Summing over the 3ᵈ sign vectors gives 3ᵈ+d·3^(d−1), since each of d positions is zero in 3^(d−1) vectors.

These state counts are conditional on the channel and update rules. The difference is a measurable way to ask which rule was implemented. It gives no preferred dimension for ordinary arithmetic or for space.
