# What if the two inputs arrive at different times?

Experimental · [Relative moments](ORIGIN.md) · [Sensor movement](ALIGNMENT.md) · [Uniform bound](sender_gap.py) · [Translated moments](gap_check.py)

A common offset of the two **inputs** preserves all three relative moments. Changing their spacing can change a hidden integer while leaving the ordinary answer intact. This is a separate effect from moving the sensors.

Use the [signed triples](TRIPLES.md) with the quartic carrier. Give the two unit pulses a little extra room. Start them at y=1/4+s₁ and y=9/4+s₂, where |sᵢ|≤1/8. Read at t=9/4, x=t−s for the same five s values. The last characteristic y=2t−s is now at least 7/2, beyond both free pulses. All other launch and detector parameters are exact.

## A timing law

Let the intended product be (a,b,c), the spacing error Δ=s₂−s₁ and k=14Δ. At leading order in the calibrated readings, the new triple is

    (a, b+ka, c+kb+k²a/2).

Every point separation increases by Δ. Consequently D₁ gains ΔD₀ and D₂ gains ΔD₁+Δ²D₀/2. The [calibration](TRIPLES.md) gives the displayed law. This is multiplication of the labels by exp(kt) truncated after degree two.

Both a and 2ac−b² are unchanged. The latter is a useful check even though it does not preserve ordinary addition. For a≠0 these two values determine exactly the orbit under unlimited real spacing changes in this leading model. Solve k from the change in b and use the second invariant for c. When a=0 the middle coefficient is fixed, and when a=b=0 all three are fixed.

## A finite success and failure

Use ε=1/(262144 N) with integer capacity N≥1. Then the results hold for the complete equations under the stated assumptions.

* If |Δ|≤1/(60N²), all three integers round correctly.
* At Δ=1/(55N²) with both inputs (N,N,N), the last answer rounds to 3N²+1. The first two remain correct.

The [moment expansion](MOMENTS.md) through fourth order still applies. The first and second free supports are disjoint, all the y integrations start before the first, and the final samples are beyond the second. The proof uses exactly those conditions. The [positive-series calculation](MARGIN.md) here extends the rectangle to 0≤y≤5. It bounds each multiplier by one and its slope by five over enlarged intervals [0,3/2] and [2,7/2]. It uses the maximum over all cells, including both edges. With 16 cells per unit, the rational bound on the remainder is 0.087 ε⁶. The same calculation also bounds the absolute series of p₂ at ε=1 by 0.53.

Combining the unchanged fourth-order area bias and the original row norms gives a total error relative to the translated triple below

    (1+4.4 × 10⁹ × 0.087) N² ε² < 0.0056.

The spacing error alone contributes at most 14 N²|Δ| in the second and 28 N²|Δ|+98 N²Δ² in the third. Taking a=N² and b=2N² attains the latter bound for positive Δ. Substitution gives both results. The small coupling makes this a proof of principle with very poor raw noise tolerance. It does not include errors in any equipment used to deliver these launches.
