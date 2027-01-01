# One straight path connects successive multipliers

Experimental · [First station](RETURN_STREAM.md) · [Contact order](linked_stream.py) · [Geometry check](link_bands.py) · [Energy carrier](ENERGY_SIGNAL.md)

**The output of one multiplier can serve as a moving input to the next without measurement, recoding or relaunch.** This is an ideal path construction for any finite line of synchronized stations. Each link has its own connectivity. The hardware layout and the next operand are supplied.

## Match the lines

Use H=40 and the [first station](RETURN_STREAM.md) with center X₀=0 and amplitude L₀=40. For each later station use the same time scale H, but longitudinal work amplitude L=160. Relative to its center, in units L, use the paths

| Role | Path |
| --- | --- |
| Work | cos θ |
| Incoming product | 0.88+0.5θ |
| New factor | 0.94+0.5θ |
| Outgoing answer | 1+0.5θ |

The downstream phase θ lags the preceding one by 2π. Place Xₖ₊₁=Xₖ+Lₖ+4πH−0.88L. Substitution makes the incoming product and preceding output identical straight lines with speed two. Neighboring work ranges are separated by 4πH−1.88L, over 201 units. No active crossing on a link can simultaneously touch both stations.

## Keep exactly one output copy

Use the same oriented separations, kernel radius 1/2 and element offsets bounded by 1/2 as at the first station. The input couplings are off below normalized work position 0.025 and on above 0.075. The output coupling is off below 0.8 and on above 0.9. Use smooth transitions.

The center gap at contact is at most 1.5/160<0.01. Outside [−3π/2,3π/2] the inputs miss the whole working range. Where cos θ≤0 the input masks are off. On the central positive half cycle an input contact puts actual work above 0.88−π/4−1/160>0.075. The function cos θ−0.5θ rises to its maximum at −π/6 and falls. It crosses the two distinct input bands on both sides.

Any active output contact has −0.413≤θ≤0.019 by the output mask and the upper work limit. On [−0.413,−0.03] the upper bound 0.5θ+θ²/2 on 1+0.5θ−cos θ is below −0.01. Thus the output meets the work only near zero with mask fully on, between the two pairs of input contacts. Gradients of the masks never act on nonzero kernels. The [energy calculation](RETURN_ENERGY.md) therefore applies with the indicated harmonic amplitude.

The check tests 125 products with each output configuration. Without the output mask the first early copy sees zero. The next two copies have opposite signs and cancel the entire product. All working packets still return. Each correct stage costs another station, a fresh factor and blank, and one period of latency. The line carries ordinary vertical means in this example.
