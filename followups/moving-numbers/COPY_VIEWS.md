# What survives when the work cloud goes back to zero?

Experimental · [Product views](PACKET_VIEWS.md) · [Copy rule](CLEAN_COPY.md) · [Moment transfers](copy_views.py) · [Overlapping controls](probe_order.py)

**Four outgoing packets can retain enough information to recover both inputs and their product after the working clouds have been restored.** One packet can carry the product alone. The other three reveal information the first one loses. They require extra interactions and a calibrated spread.

## A family of reciprocal copies

Write (u,v) for a canonical pair in the source and (x,y) for a new receiver. During a complete contact use the [weighted internal law](DRIVER_RECOIL.md) with generator −x F(au+bv), where F(z) is z or z². This choice of F is an explicit change to the device. For a source element of mass m and a receiver element of mass n the changes are

    z = au+bv,
    Δu = −nxb F′(z),       Δv = nxa F′(z),       Δx = 0,       Δy = mF(z).

The combination z and receiver coordinate x stay constant. Hence contributions for this one contact commute even for arbitrary correlations with longitudinal position. If the new receiver is centered horizontally, every source element is restored once the contact finishes. If it is also centered vertically, its finished vertical mean is the mean of F(z) in the source. Each successive contact must wait until the previous one has finished.

## Four outgoing packets

Use the following readings on the finished product before running the work sequence backwards.

| Packet | Mean received | Role |
|---|---|---|
| 1 | mean v | Ordinary product P |
| 2 | mean u | First input a |
| 3 | mean (u+v)² | First quadratic reading C |
| 4 | mean (u−v)² | Second quadratic reading D |

The [initial product blank](PACKET_VIEWS.md) has zero means, known horizontal variance σ²>0 and zero covariance. A horizontal translation by a followed by a shear of strength b sends u to u+a and v to v+b(u+a). Thus (C−D)/4 is the final mean of uv, and the second input is

    b = ((C−D)/4 − aP)/σ².

This uses multiplication, subtraction and calibration in the observer. The transmitted means are ordinary packet values, so further [arithmetic gates](PACKET_CAPACITY.md) can perform these steps if a known constant 1/σ² is also prepared. The inverse variance sets the error amplification. A point with no horizontal extent cannot supply this reference.

The program uses a four-lobe blank with σ²=1/64. It checks 225 signed pairs exactly. After the inverse contacts every input and working lobe is restored. The copies distinguish 0 × 7 from 7 × 0. They do not reconstruct an arbitrary unknown microscopic state.

## Why order and output space matter

Copying a full canonical pair into one new pair while fixing the source everywhere would send (u,v) to (u,v,u,v) on the initially blank slice. The sum of both canonical area forms pulls back to twice the original form, impossible for a canonical map. This is the restricted classical copying obstruction discussed by [Aaron Fenyes](https://arxiv.org/abs/1010.6103). Additional machine state changes that question. Here each output encodes a number in a vertical shift with horizontal positions fixed, contributing zero area on that slice.

Even when the source returns exactly, nested readings can be wrong. Start a unit source at (2,3). Split each of the u and v receivers into equal lobes at horizontal positions +1 and −1. A first u lobe at +1 raises source v by 1/2. Let both v lobes pass before the last u lobe undoes this. The source ends at (2,3), but the v receiver reports 3.5. Across all 24 lobe orders, 16 give incorrect means and all restore the source.
