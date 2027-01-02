# What changes if we observe the preparation?

Experimental review control · [Scope of uniqueness](SCALAR_IDENTIFICATION.md) · [Local pulses](EVENT_PULSES.md) · [Verifier](preparation_pulses.py) · [Control](pulses_only.py)

**Counting contacts in a single ordinary product XI gives away the total population N. With this extra observation the signed reading v can recover the entire packet.** The distinction matters whenever a simulator records all contacts automatically.

## A concrete reconstruction

The binary table has identity I. Form XI with every cross-pair included. The product is still X. If a detector counts those contacts it has learned N=i+a+b+c. Initially v=i+a−b−c, so (N+v)/2 and (N−v)/2 give the two group totals.

Run four further experiments in distinct chambers. Each row permits just the indicated reaction. The sensor records changes of v relative to the start of that chamber.

| Start | Contact | Change in v | Final number of changes |
| --- | --- | ---: | ---: |
| X+I | II | −1 | i |
| 2X | AA | −1 | a |
| 2X | BB | +3 | b |
| 2X | CC | +3 | c |

For II a single participant survives, so the added I is essential to this formula. A doubled input without the extra I would give max(0,2i−1) changes there. Every other contact spends two of its own type and never reproduces it.

Wait until the first two counts sum to (N+v)/2 and the last two to (N−v)/2. All are then final. If each chamber also reports its event pulses, even v is unnecessary. Stop when the four local event counts sum to N. The audit checks that stronger control on 1,296 packets.

## Consequence for future runs

Record the exact moment the detector starts. Give the decision procedure only the fields available after that point. In particular, logging the number of preparation contacts is equivalent to supplying a second measurement here. The earlier signed-reading obstruction begins **after** preparation, when no such count is available. It survives that restriction. The present example rules out extending the conclusion to every instrument that can watch a preparation.
