# How much heading memory is needed?

Experimental · [Two probes](RING_PROBES.md) · [Verifier](ring_refresh.py) · [Control](ring_refresh_check.py)

At each match independently keep the heading with probability p, drawing afresh otherwise. Separately give each particle a Poisson clock of finite rate ρ that redraws its heading fairly. These clocks can even be faster than the hops.

Multiply both fifth-order contrasts by **p**. There is no dependence on ρ at this order. In the [only contributing sequence](RING_MEMORY.md), the first contact precedes any informative hop. The middle contact transmits an already used heading with probability p. All other contributions agree with fresh headings. An extra refresh takes an extra generator operation. A stationary leading refresh averages to zero. A trailing one cannot affect the last pair count. Inserting the refresh generator on the moving particle on either side of the middle contact erases the direction dependence, leaving just its negative diagonal. Thus the change to the sixth derivative contrast from switching on ρ is −2ρ times the fifth derivative contrast. Unused headings average out exactly. The second program tests both slots together in the full generator.

A known p>0 preserves the two-probe inverse in ideal derivatives. For unknown p, singleton I at p=1 and singleton A at p=1/3 have the same two **differences** and initial data. A calibration packet of one known I gives p from four times its scaled J difference. This example makes no claim about all higher readings. At p=0 the projected law is closed and every label split is lost, at all times.

This is a local statement at time zero. Taking very rapid redraws at a fixed observation time is a different limit. The scale of a finite probability gap matters.
