# Can a traveling direction carry a calculation?

Experimental · [Current packets](polarization.py) · [Matrix comparison](diamond.py) · [Memory cost](ZERO.md) · [A fixed reader](RATIO.md)

**Two encounters can give a visible product while the length of the moving vector stays constant.** The part that leaves the measured direction moves into other directions. Sending it back can change a later answer.

A unit vector starts along axis zero. Rotate it in the plane of axes zero and one with cosine 3/5 and sine 4/5. Its first component is now 3/5. Use the same angle again.

| Plane for second rotation | Final vector | Reading on axis zero |
|---|---|---:|
| Zero and two | (9/25, 4/5, 12/25) | 9/25 |
| Zero and one | (−7/25, 24/25, 0) | −7/25 |
| Zero and one, opposite angle | (1, 0, 0) | 1 |

The new axis begins empty in the first case. This is the precise reason ordinary multiplication works there. A second reading on axis one can tell which sign the first angle had, even when the primary result cannot.

## Local transport

A right-moving real vector field r and a left-moving skew-symmetric matrix field K satisfy

    (∂ₜ−∂ₓ) K = 0
    (∂ₜ+∂ₓ) r = 2 K r.

They can be prepared independently with disjoint supports. The derivative of the squared vector length along a right-going ray is 4 rᵀ K r=0. Both integrated squared norms are conserved. The coupling is one-way in these variables. There is no exchange of energy between these two fields.

Take K(z) on an interval of the left-moving coordinate z=x+t to be k(z) times the generator of a plane rotation. Along a right-moving ray dz/dt=2. The total rotation angle is exactly ∫k(z) dz, irrespective of its pulse shape. Place a sequence of such pulses to the right of the starting vector. Every part of the right-moving packet meets them in order. Each rotation is an exact transfer, including for smooth finite-width pulses. The checker represents completed isolated rotations by rational sine and cosine pairs. It tests 625 four-pulse programs and runs each in reverse.

A chosen factor b with |b|≤1 enters through an angle having cosine b. Preparing this angle, aligning the axes and selecting the measured coordinate are real inputs to the construction. For a pulse of width W, Cauchy–Schwarz gives ∫k² ≥ (∫k)²/W. Stronger localization has a cost even in these normalized units.

## Where this equation comes from

The starting point is the classical factorization of a group field into opposite traveling factors, as in [Atanasov, Furlan and Hadjiivanov, equations 1.1 and 1.3](https://arxiv.org/pdf/hep-th/0311170#page=2). We use an orthogonal matrix example on a line, without quantization or a periodic boundary. All the needed identities can be checked directly.

Write z=x+t, ξ=x−t, G=A(z)B(ξ) with A and B proper orthogonal. Let K=G_z Gᵀ and R=G_ξ Gᵀ. Then K=A′Aᵀ and R=A(B′Bᵀ)Aᵀ, hence R_z=KR−RK. If all rotations in A fix one reference axis e, then r=Re satisfies the vector equation above. A right pulse with initial current r eᵀ−e rᵀ, perpendicular to e in its vector component, realizes this column. In contrast, the current GᵀG_ξ=BᵀB′ is independent of A. The choice of frame matters.

For a raw matrix measurement one can instead rotate the reference column in B toward axis zero and sample G in that row and column. The resulting entry is the carrier sine times the product of the cosines. The separate checker uses

    G(x,t+1) = G(x+1,t) G(x,t−1)ᵀ G(x−1,t).

This exact sampling identity follows by cancellation of adjacent inverse factors. The checker verifies all 336 interior samples. But the initial matrix A already contains products of earlier rotations on its plateaus. A demonstration with G alone could therefore put part of the answer into the preparation.

## Interpretation

The local currents remove the need to prepare those cumulative matrix entries. They still admit an exact description by free transport and a change of frame. This is a concrete example of different readings of one evolution. It supplies no evidence for a new fundamental interaction. It is also distinct from the [mutually coupled strings](TRAVELLING.md), where a correction to the source motion is necessary.
