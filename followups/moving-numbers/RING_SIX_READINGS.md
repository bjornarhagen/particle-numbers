# Six settings recover exactly what the scale can see

Experimental · [Eight-name example](RING_POSITIVE_EIGHT.md) · [Timing formulas](RING_FOUR_SIGNATURES.md) · [Verifier](ring_six_readings.py) · [Control](ring_six_readings_check.py)

Draw one particle from a fixed unknown mixture R on each trial. Prepare the rest by name. Assume the eight-name family at N = 1000, an unknown common w between 0 and 1/1000, and known common positive heading retention ρ and rates.

**Three particles can recover five group totals. Four particles can also tell X₁ from X₂ and X₃ from X₄. No number of particles can separate an even mix of X₁,X₂ from an even mix of X₃,X₄.** This is about exact probability laws across repeated preparations. A setting can require many trials.

## Six placements

Read the normalized leading coefficient L in the linked timing formula. Brackets denote consecutive sites. D excludes retention and halves ties.

1. Place [R][z][E] for z = E, X₁, Y₅, Y₆. Each gives 10 + ρ(D(R,z)+D(E,z)).
2. Place [Z][R x][Z] for x = X₁, X₃. Each gives 76 + 4ρ²D(Z,R)D(Z,x) + 4ρD(Z,Rx). Here Rx means the product distribution, and D extends bilinearly.

The first four rows with the known total have rank five. They depend only on E, all four X together, Y₅, Y₆ and Z. Identical X donor rows and columns make those totals sufficient for every experiment of at most three particles since only the first donation matters. Subtracting known constants and dividing by positive ρ preserves rank.

The two additional rows recover the two internal differences. At full retention the coefficient gaps are approximately 0.242040 for X₁ versus X₂ using x = X₁ and 0.062473 for X₃ versus X₄ using x = X₃. The cross gaps are zero. At other positive retention both gaps scale by ρ since the quadratic term uses only known totals. The resulting rank is seven. The rows agree at both endpoints in w and vary affinely, so one calibration works throughout. Zero retention reduces the entire reading to total mass.

The remaining line H = X₁+X₂−X₃−X₄ is invisible for all sizes by the branch argument in the construction. These six settings span the observable linear readings on a source. The dimension argument concerns individual scalar linear measurements, since one full history law could carry several measurements.

## Calculate with the observed data

Discard the u coordinate of the construction. In the remaining coordinates multiply in four independent parts.

* m gives ordinary count.
* (l,v) multiplies as (ll′, lv′+vl′), the product rule for a value and its first derivative.
* p+a/125 and p−a/125 multiply as two real numbers.
* q+i h/√498500 multiplies as a complex number, with i² = −1.

This arithmetic is common to every w. It keeps all the observed coordinates and exactly discards H. Conversely any common linear map preserving multiplication into the same target must kill the difference between the two Y products, hence H. That is why it can never do better here. The [common arithmetic counterexample](RING_COMMON_GAP.md) explains why this match is not automatic.

One can store the complex component as two real numbers. A single real scalar arithmetic misses X₃ versus X₄ completely. Even a real value with finitely many ordinary Taylor coefficients misses it. Indeed the identity of the complex factor must map to an idempotent. In a truncated real Taylor ring this is zero or one by looking at the constant term and the lowest nonconstant coefficient. One would require a real constant squaring to −1. Thus the whole complex factor maps to zero. The X₃ and X₄ coordinates agree everywhere else.

This locates an additional perspective in a designed model. We deliberately supplied the quadratic multiplication. The test shows which part of that design survives when we restrict ourselves to weight.
