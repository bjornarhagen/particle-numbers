# Four particles and a controlled random draw can recover any finite light table

Experimental · [Replacement example](RING_REPLACEMENT.md) · [Four-light formulas](RING_FOUR_SIGNATURES.md) · [Finite time grid](RING_FINITE_GRID.md) · [Verifier](ring_uniform_probe.py) · [Control](ring_uniform_probe_check.py)

**In this contact model, the same intervention works for any known finite number r of light types.** The table can be stochastic. No identity, associativity, mixing or invertibility assumption is needed. Four particles per launch suffice and three can fail for r ≥ 3. The price is a specific new experimental control.

All inputs have known labels and chosen sites. All initial headings are independently fair, with known common positive rates and a common **unknown positive** retention p. Use two settings. In one let the original unordered table T act. In the other replace each output independently with probability δ, for a known 0 < δ < 1. A replacement is uniform on the whole alphabet. Check for matching parents **after** that choice, using the same p. The observer records only weight.

## The inversion

Let J be the uniform table and h = 1−δ. The controlled table is hT+δJ. Write d, M for the original [three- and four-particle readings](RING_FOUR_SIGNATURES.md) and d′, M′ for the controlled ones. All these arrays are known from one-survivor probabilities.

    D(u,z) = (p/r)(1 − 1{u=z}/2)
    d′ = h d + δ D.

D is the donation array for J. Read p from any diagonal as 2r(d′(x,x)−h d(x,x))/δ. For each x,y,z expand the two successive random choices.

    M′(x,y,z) = h² M(x,y,z)
              + δ² (p/r)(1−1/(2r))
              + hδ [ Σᵤ d(u,z)/r + (p/r)(1−Txy(z)/2) ].

The δ² term uses the uniform average of D. For the cross term, a uniform first output followed by the original contact gives the column average of d. An ordinary first output followed by a uniform product gives the remaining term. When the incoming label equals z, there are two eligible parents and its chance of donating is halved. This is the only unknown term. Subtract the other quantities and solve for Txy(z).

Three or four particles at three consecutive sites on a four-site ring suffice. The [finite grid](RING_FINITE_GRID.md) gives a common finite list of deadlines for exact probabilities if desired. The number of labelled settings grows with the alphabet. The coefficient of the entry is −hδp/(2r). Small p, large r and nearly pure settings make this a poor numerical inverse. An equal mixture maximizes that coefficient in magnitude, without necessarily optimizing sampling cost.

## Why three can fail

For three labels 0,1,2 take two tables that always return 0 except on 00. Set that output to 1 in the first table and 2 in the second. Neither matches a parent there. All directed donation probabilities agree under both settings and indeed for every common mixture fraction. With at most three particles the first contact is the only one whose donor can affect later weight. No weight history with that budget resolves the two tables.

The verifier recovers both [five-type examples](RING_HIDDEN_FAMILY.md) and a nonassociative table using actual shortest paths. The control supplies independent donor averages from strictly positive tables at several replacement rates. If contact order was hidden, this experiment measures only its unordered average. If replacements always get fresh directions the cross term that tests equality disappears. This is an active test of a supplied family of laws, with no claim that unrestricted arithmetic is recoverable from particle counts.
