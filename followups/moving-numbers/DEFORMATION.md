# An incoming pulse that vanishes from all three arithmetic readings

Experimental · [Moment expansion](MOMENTS.md) · [Remainder](MARGIN.md) · [Exact deformation](deformation.py) · [Centered check](deformation_check.py)

**An empty slot and a nonempty one can agree on all three moment coordinates yet give different physical outputs.** We can prove a difference for the full evolution at a fixed coupling. The guaranteed gap is tiny. Detecting it would be a separate problem.

Set u=z−1/2 in the first slot. Keep the carrier φ(s)=16s²(1−s)² and second pulse h(y)=φ(y−2)/4. Compare silence with

    g(z) = φ(z)(u³−u/12).

The zeroth and second centered moments vanish by reflection. For the first, the factor 1/12 is the ratio ∫φu⁴ / ∫φu². Thus all three moments also vanish in the original coordinates. The next centered moment ∫u³g is 1/20790. This shape falls outside the three-parameter launch family.

## What the arithmetic projection loses

The [expansion](MOMENTS.md) gives D₀=D₁=D₂=0. The cubic ∫g³ vanishes by reflection. But the cumulative exposure G(z)=∫₀ᶻg enters the reaction term through

    B_g = ∫g²G = 8/3872254815.

Consequently p₂ has the single fourth-order term −ε⁴ F(s)(2/15)B_g/128. The three arithmetic rows reject this direction. At the edge s=1 the actual coefficient is −1/871257333375. The empty slot makes p₂ identically zero.

Take ε=1/2048. The [uniform bound](MARGIN.md) still applies. For v=|u|≤1/2 the extra polynomial factor has magnitude ≤v(v²+1/12)≤1/6 and derivative magnitude ≤3v²+1/12≤1/2+3v. These fit the existing amplitude and derivative envelopes in every cell. The omitted terms are at most 4.3 × 10⁻⁶ ε⁶. Thus the signal at the edge is negative by more than 6.9 × 10⁻²⁷. The two arithmetic outputs both round to (0,0,0) using capacity one, since the three rows reject the fourth-order term and the previous absolute error bounds apply.

There is a distinction between retaining the answer for a specified arithmetic reader and retaining the state for a later interaction. The missing quantity here is a cubic measure of the shape. It would be a mistake to label it a fourth multiplication coordinate without a composition law.
