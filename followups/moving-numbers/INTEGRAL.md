# Running the full interaction

Experimental · [Three integers](TRIPLES.md) · [Full solver](integral.py) · [Sweep](sweep.py) · [Bound](MARGIN.md)

**One set of five readings recovered all three integers for each of 729 pairs** with entries −1, 0 or 1 at inverse coupling 16 in this simulation. The strongest and weakest readouts had very different errors. Weakening the interaction too far made the numerical result worse.

## Example

The two senders encode (2,−1,0) and (3,4,0) at capacity 4, with ε=1/16. Read once at t=2. No term of the nonlinear force is removed.

| Polynomial degree per interval | First | Second | Third |
|---:|---:|---:|---:|
| 12 | 5.9999965 | 5.0162978 | −4.3010867 |
| 18 | 5.9999965 | 4.9995716 | −3.9857664 |
| 26 | 5.9999965 | 4.9995717 | −3.9857681 |
| Target | 6 | 5 | −4 |

The exact answers are 2×3, 2×4−1×3 and −1×4. The last two operations are the reference calculation. The wave reader itself uses a fixed matrix and rounding.

## How to evolve without truncating the coupling

Use s=t−x, y=t+x. S and Y integrate in s and y from zero. Set δ=ε/4 and λ=δ². Write U=u₁/δ, W=u₂/δ², v and w for the actual left pulses. Define

    B(Z) = 2Z + S∂y Z + Y∂s Z.
    q = f − λ B(Uv)
    Q = (S−Y)(vq) − λ B(Ww)
    U = SY(vq) + λ(Y−S)(Ww)
    W = SY(wQ)
    v = g + λ SY(Uq)
    w = h + λ² SY(WQ)
    p₂ = −λ (S+Y)(wQ).

Here q=q₀ and Q=q₁/δ. Integrate the wave equations with 4∂s∂y on the left. In particular the spatial derivative ∂y−∂s in the strain produces both differentiated integrals in B. Its endpoint contributions combine with the explicit strain correction to give the term 2Z. The incoming product terms vanish at the two initial edges. The leading incoming displacements of the left pulses are g,h.

Represent each unit interval by values at Chebyshev nodes including both endpoints. Start the generated waves at zero and the others at g,h. Iterate the displayed integral equations ten times. On the final diagonal y=4−s interpolate the numerical values at all five sensor positions. Apply the reader to their values in ordinary double precision. Check the change of the last two iterates, then increase the polynomial degree independently. A stationary numerical iterate alone cannot establish continuum accuracy.

## Where it fails

At capacity 1 and inverse coupling 16 the largest absolute errors on the 729 pairs at degree 26 were approximately 0.00000145, 0.000253 and 0.00821 respectively. In a separate sweep of 81 signed pairs at capacity 3 and degree 22, 36 failed at inverse coupling 4. None failed at 16. At 65,536 all 81 failed in the recorded run. The exact count near the numerical limit may depend on the platform.

In exact arithmetic weakening the interaction suppresses the higher corrections. In this implementation two output signals shrink with the fourth power of coupling and the dominant profile shrinks with the second. Extracting a small difference between large terms eventually loses precision. The [proof for a sufficient calibration](MARGIN.md) concerns the continuous model with a prescribed absolute error at its final detector. It gives no guarantee for double precision or these particular meshes.
