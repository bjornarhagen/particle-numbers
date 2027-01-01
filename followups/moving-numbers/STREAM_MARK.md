# Mark a valid zero with the same inputs that performed the calculation

Experimental · [Moving stream](RETURN_STREAM.md) · [Reciprocal passes](stream_mark.py) · [Stale controls](mark_controls.py) · [Partial passes](PARTIAL_MARK.md)

**Zero times seven and an absent input can leave the same ordinary answer. Unit mass can distinguish them if the apparatus records it.** Each input may have any signed mean strength, including zero. A present input has positive weights totaling one. A missing input has no elements.

## A second canonical pair

Give work and output another weighted pair w,z, initially zero. During the original across, shear and copy contacts use the following generators. Multiply each by driver mass m and target mass n. Lowercase coordinates describe the target. Capitals describe the driver.

| Contact | Generator divided by mn | Marker change on a complete forward pass |
| --- | --- | --- |
| A across | Vv + z | w gains m |
| B shear | −Vu²/2 − w²/2 | z gains mw |
| Work copies to output | −Vu − Zw | output z gains mZ |

The original arithmetic is unchanged. Each copy also changes the driver's W by −nw. A fresh outgoing blank with zero horizontal mean in each pair leaves the driver unchanged after the copy. The two inverse encounters restore the work and both inputs, including the marker. The [fixed three lines](RETURN_STREAM.md) still solve the equations, since within each encounter all the generators commute.

With both inputs present, w becomes one at A and z becomes one at B. An output passing in the central gap receives z=1. If either input is absent, or if the full copy occurs in any other gap, it receives zero. This detects a completed pair in a particular execution. The marker is an added physical memory. It is not computed from the sign or magnitude of the product.

## Failure tests

The verifier compares 720 cases covering absent inputs, five read times and signed values. A genuine zero is marked in 21 cases. A separate control passes an old 6 with a one mark through a slot with A absent. It still reports (6,1). Substituting a different full input is equally invisible. Half the expected A mass and twice the expected B mass also multiply to one.

A fresh blank, correct source identity, unit normalization and the [crossing order](RETURN_STREAM.md) are independent assumptions. A missing output gives no observation at all. The device needs an additional protocol to associate a received packet with a requested computation. No finite waiting time follows from this mark.
