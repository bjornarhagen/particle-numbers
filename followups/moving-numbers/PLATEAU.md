# Flat sections protect the ordinary reading

Experimental · [Original failure](POSITION.md) · [Matrix](plateau.py) · [Independent integration](plateau_check.py) · [Position tolerance](FLAT_ERROR.md)

**Four probes on a level part of the wave and a fifth in a quiet interval separate the same three coefficients.** A position error inside one of those regions leaves the entire leading profile unchanged at the probe. The smaller terms still vary. The two signed input encodings and the forces stay the same.

## A different carrier

Set r=1/16. Define the carrier f(s) by the rise 3u²−2u³ with u=s/r on [0,r], followed by a constant 1 through 13r. Reflect the rise to fall through 14r, then stay at zero. Keep the first two primitives F,J from the [response formula](MOMENTS.md). Put the nominal sensors at s equal to 2r, 5r, 9r, 12r and 15r on the diagonal x=2−s, t=2.

| Region | f | F | J |
|---|---:|---|---|
| Top | 1 | s−r/2 | F²/2+r²/40 |
| Quiet tail | 0 | 13r | 13r(s−7r) |

These formulas follow by integration. In the tail the center of the symmetric carrier is 7r. Although the current has stopped there, both primitives retain information.

Use the rows (f,F,J,f F²,F³) at these five positions. On the top every column is a cubic or lower polynomial in F. The four distinct points determine that cubic. The only dependency among the five columns on the top comes from J=f F²/2+f r²/40. At the last point J is nonzero while the right side vanishes. Thus the matrix is invertible. The receiver uses its inverse with the same [three final combinations](TRIPLES.md).

## Costs

The leading vector at the sensors is proportional to (1,1,1,1,0). It stays so under any independent displacements up to r that keep the points in their designated intervals. The code checks all 243 combinations of the center and the two endpoints of each tolerance interval. This protects only the leading vector. The [full guarantee](FLAT_ERROR.md) has a much smaller position budget.

The carrier has integrated square 223/280, compared with 128/315 for the quartic. The input energy in this right-moving component has almost doubled. The weak readings continue to amplify velocity errors at fourth inverse power in the coupling. The price of improved placement tolerance includes a new transmitter shape and the new fixed matrix.
