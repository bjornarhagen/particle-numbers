# Which speed preserves the first input's shape?

Experimental · [Moving detector](TRAVELLING.md) · [Scale check](precision.py) · [Independent time windows](rays.py)

**A detector moving with one wave sees the same part of that wave throughout the encounter.** In the leading approximation the other wave sweeps past in full. The first profile survives multiplied by the second one's total. This distinguishes a moving detector from a [stationary record](OVERLAP.md).

## A boundary case of the grouping test

Let f and g move at speeds +1 and −1. Integrate their overlap along x=ξ+ct. Normalize by two. The result at c=1 is

    2 ∫ f(ξ)g(ξ+2t) dt = f(ξ) ∫ g.

This is the ray calculation behind the leading term of the [continuous construction](TRAVELLING.md). At general c the encounter coordinates u,z contribute at ξ=(1+c)u/2+(1−c)z/2. At c=1 the second coefficient vanishes, outside the strictly positive range in the [grouping theorem](GROUPING.md).

Indeed the ideal operation B(f,g)=f∫g is already associative on full profiles. It is generally sensitive to input order. If a reading P also treats the two orders alike, take any fixed unit-area g. Then P(f)=P(B(f,g))=P(B(g,f))=P(g∫f). So commutativity alone now selects total, with no continuity hypothesis. The exact identity is for the ideal leading operation. The physical model has a bounded remainder.

## What exact integer recovery would cost

This is the initial conservative estimate. The [improved bound](CALIBRATION.md) keeps the proof below as a baseline and uses the support of the pulses to reduce the sufficient precision.

Let N≥1 bound the absolute value of L+1 signed integers m₀,…,m_L. Use φ(s)=16s²(1−s)² on [0,1] and zero outside. Supply f=(m₀/N)φ(−x) and gⱼ=(mⱼ/N)φ(x−2j+2). Each shape has area 8/15 before amplitude scaling and derivative bounded by 16/(3√3). Let T=L. Set

    1/ε = ceiling of 24 T² sqrt((30T)^L N^(L+1)).

This meets the small-coupling requirement. Integrate p_L on [T−1,T] at time T, multiply by (−4/ε)^L (15N/8)^(L+1), then round to nearest. The [error bound](TRAVELLING.md) gives a scaled error at most

    80 ε² T⁴ (30T)^L (15/8) N^(L+1) ≤ 25/96 < 1/2.

So the rounded result is the exact signed product under the stated assumptions. This is an area measurement at one time. There is no intermediate readout, reset or per-slot forcing. The inputs, order, coupling, gain, read time, collection interval and resolution are supplied.

| L | N | Inverse coupling | Absolute gain | Additional error in area safe below |
|---:|---:|---:|---:|---:|
| 1 | 2 | 263 | 1.48×10⁴ | 1.62×10⁻⁵ |
| 2 | 3 | 29,930 | 2.55×10¹² | 9.39×10⁻¹⁴ |
| 3 | 3 | 1,659,817 | 2.93×10²³ | 8.17×10⁻²⁵ |
| 4 | 5 | 309,114,038 | 1.69×10⁴¹ | 1.41×10⁻⁴² |

The margins in the table are rounded down. They cover additive uncertainty of the last area only. This sufficient calibration becomes severe quickly. It gives no lower bound on the precision needed by all designs. The rule recovers a product from small motions even while the total energy of the closed wave system stays fixed. Resolving the signal is part of the cost.
