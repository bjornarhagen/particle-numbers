# An exact false zero with finite waves

Experimental · [Mixed obstruction](APERTURE_LIMIT.md) · [Field simulation](aperture_null.py) · [Rational sign bounds](null_bracket.py)

**One spatial average of the fully interacting wave can be exactly zero for a nonzero product of signed areas.** A point reading at the center distinguishes this case from silence. The result concerns arbitrary real inputs at fixed time. Very small products can fall between the allowed values in an integer experiment.

## A bracket for the actual equations

Use the [level central carrier](CARRIER_ERROR.md) with a=1 and b=1/2 there. Set ε=1/2, λ=1/64 and α=1/20000. Write φ(t)=16t²(1−t)² on each unit slot and use t locally. The two incoming pulses are

    α φ(t)/4,      α φ(t) (b+2t−1)/4.

Here b is a new real parameter between −0.000005 and −0.000003. Before scaling the two amplitudes are bounded by one and slopes by five. Average the final p₂ uniformly on |s−1/2|≤r=1/10. This interval is inside the flat portion. The silent comparison replaces the second sender by zero.

Divide the measurement by λ α² M² with M=2/15. In the [mixed series](RELATIVE_SERIES.md) all odd powers of s−1/2 integrate to zero. The first two even terms give

    b + λ r² [(2+1/28)b + 1/7] / 6.

Indeed ∫φ(t)(t−1/2)²/∫φ=1/28. Expanding the half square of the separation gives D₂/M²=(2+1/28)b+1/7. For x=9λr², the remaining even terms cost at most x²/(24²(1−x)M²). The [full-equation bound](SIMPLE_ZERO.md) on nonlinear terms gives an additional 0.29 ε⁴ α²/(λ M²). Their sum is below 0.0000004.

At the endpoints the retained answer is below −0.00000128 and above 0.00000072 respectively. Continuity gives an exact zero of the full measurement strictly between them. The product of the actual areas is α² M² b, of magnitude greater than 1.33 × 10⁻¹⁶. At the center alone the normalized mixed result is b and the same nonlinear allowance keeps it strictly negative.

## A larger numerical test

Independently the panel solver uses the same form of pulses with α=1/4. The code names the constant term αb in the second bracket b. A secant estimate gives αb approximately −9.30032 × 10⁻⁷. The corresponding area product is about −4.13 × 10⁻⁹. Degrees 10, 14, 18 and 22 give nearly zero averages and central readings near −6.46 × 10⁻¹¹. This is a numerical control. The earlier interval proves the exact claim at its smaller amplitude.

## More than one window

Consider any finite list of independent integrable density measurements supported inside the plateau, including signed weights. Keep the coupling fixed and use a fixed nonnegative smooth first pulse of unit area scaled by a small positive amplitude a. Vary the second pulse h. At a=0 use the limit of the velocity divided by λa. The derivative of this normalized vector in h at h=0 is the list of mixed measurements.

Those linear measurements, together with ∫h, are independent as functionals of h. Suppose a combination of the aperture densities w has response equal to c∫h. By the [zero-average argument](APERTURE_LIMIT.md) applied to the spatial kernel minus c, the kernel reading is constant c at every separation. The concentration argument forces c=0. On the plateau f=1 and F=s−1/2. Equating powers of separation says w annihilates the constant and every monomial of degree at least two in F. Those polynomials form an algebra separating points, since they include the cube. They are uniformly dense by Stone–Weierstrass. Hence w vanishes, proving independence.

Choose finitely many smooth directions for h on which the augmented derivative matrix is invertible. The convergent wave expansion gives an analytic extension after division by a because every term contains that factor. Invertibility persists for sufficiently small nonzero a. The inverse function theorem on this finite set of directions gives all sufficiently small vectors of averages and prescribed second area, including zero averages with nonzero area. Dependent windows can be discarded first. The size of this neighborhood can depend on the chosen windows.

The claim concerns a fixed finite collection of spatial integrals of the last velocity in the specified interval. It leaves open observations of other fields, longer histories or a restricted alphabet.
