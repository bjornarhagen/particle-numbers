# Give every particle the same motion law

Experimental · [Earlier directional assignment](RING_WALK.md) · [Verifier](ring_headings.py) · [Control](ring_heading_control.py)

Does a hidden difference require giving B and C different directions? Consider this alternative. Every initial particle, light or heavy, independently chooses a fair direction and keeps moving that way at unit hop rate. The same rate-one reaction clock applies to every unordered pair at one site. Choose multiplication order fairly. Leave the outputs there.

Compare two ways of assigning headings after contact.

- **Fresh.** Draw a new independent fair heading for every output.
- **Survivor.** If an output has the same species as an input, let it keep that input’s heading. Choose fairly between identical candidates. All other outputs get independent fair headings. The four-species table has at most one match per reaction.

This is an explicit extra rule about identity. For example, when A acts on B the product is C, so the direction is drawn afresh. In the other order the product is B and keeps moving. No choice of absolute clockwise direction is tied to any label. A heading can equivalently stay undecided until the first hop, since survival decisions do not look at its sign. A zero in the code means this delayed draw, never zero speed.

## The control erases the labels exactly

Forget whether each light is I or A and whether each heavy is B or C. Keep every position and heading. Under fresh draws this description has a closed evolution. All lights move by the same law and all heavies do too. Two lights produce a light, light plus heavy gives a heavy, two heavies give two lights and a heavy. The new headings have the same law for every choice of the forgotten labels. Therefore **no weight history can recover either split** from the same projected initial law. The control checks the projected rates for 720 labelled two-particle configurations. The argument applies at all sizes.

Retaining headings for matching species breaks this closure. For example a previously moving B encounters a still undecided I or A. B always keeps its heading with I. With A the output needs a new draw half the time. This observation is about the transition law. To see whether a scale can detect the difference we must also average over actual initial states and all reaction histories.

The verifier uses independent uniform starting positions and exact derivatives of terminal weight probabilities. It finds a difference for IBB versus IBC with survivor memory. It finds none for BB versus BC. So this example has no assigned type drift and no direct two-heavy signal. The extra rule about persistence matters. It does not establish collective alignment or a spontaneous preference for an absolute direction.
