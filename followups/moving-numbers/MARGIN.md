# A finite guarantee for the three readings

Experimental · [Input and output](TRIPLES.md) · [Integer bounds](tail.py) · [Weight budget](weight_budget.py) · [Sharper calculation](SIXTH.md)

**One fixed choice works for the entire input range.** For the [two signed triples](TRIPLES.md), with all six entries bounded in magnitude by N≥1, choose ε=1/(300N). In the exact continuous model all three weighted sums differ from their target integers by less than 0.22. The [sixth-order calculation](SIXTH.md) gives a considerably less demanding choice. This page gives a simpler proof as a comparison.

The bound is on the ideal receiver at a specified time. At these conservative settings, additional absolute errors strictly below 8 × 10⁻²¹/N⁶ on each of five velocity samples are sufficient. This small tolerance motivates a closer look at the cost of precision.

## Power series on a bounded rectangle

Use the equations in [the integral solver](INTEGRAL.md). Let I and J integrate from 0 in s and y, on 0≤s≤1, 0≤y≤4. Write δ=ε/4 and λ=δ². For a bound let each symbol stand for a power series with nonnegative coefficients dominating the absolute values of the corresponding field coefficients. We use nine bounds.

| Symbol | Physical quantity bounded |
|---|---|
| q | q₀ |
| b | both p₁/δ and q₁/δ |
| u | u₁/δ |
| v, a | v₁ and its time derivative |
| d | p₂/λ |
| w | u₂/λ |
| z, c | v₂ and its time derivative |

Put R=I+J and P=IJ. The two incoming multipliers are g,h. The incoming carrier is f. The following positive expressions bound the new coefficients given bounds on the right.

    q ≤ |f| + λ R(vb + ua)
    b ≤ R(vq) + λ R(zd + wc)
    u ≤ P(vq) + λ R(wz)
    v ≤ |g| + λ P(uq)        a ≤ |g′| + λ R(uq)
    d ≤ R(zb)                w ≤ P(zb)
    z ≤ |h| + λ² P(wb)       c ≤ |h′| + λ² R(wb)

For example ∂ₜq₀+∂ₓp₀=ε(v₁p₁−u₁∂ₜv₁). Averaging the two characteristic equations supplies ε/4 times the two ray integrals. The v₁ force is εu₁q₀ and the wave kernel in (s,y) integrates with factor 1/4. These give the first and fourth lines. In the same way the second load uses u₂ and q₁, contributing λ². The displacement equation for u₁ includes a spatial derivative. Integrating that derivative yields a difference of ray integrals, bounded by their sum. On the two incoming edges all correction data vanish. There is no assumption about the sign of the actual coefficients.

At degree zero the right sides can be evaluated in order, starting with q,v,a,z,c, then b,u and finally d,w. Subsequent degrees use the same order. Hence coefficientwise bounds on all nine variables follow by induction.

## How a finite calculation covers infinitely many terms

For truncation k, store the first k nonnegative coefficients separately. In entry k store an upper bound for the sum of coefficients of degrees j≥k weighted by 16⁻⁽ʲ⁻ᵏ⁾. These entries bound the tail divided by λᵏ for 0≤λ≤1/16. For multiplication combine entries i,j into degree min(i+j,k), dividing by 16 to the power max(i+j−k,0). This accounts for the weights already in the two tails. A factor λ shifts one entry and divides the part already in the tail by 16.

Divide each unit interval into n closed cells, using upper bounds throughout each cell. Integrating a positive bound includes all preceding cells and the entire current cell. The maximum of φ on a cell occurs closest to its center of symmetry. Bound |φ′| by multiplying separate maxima of 16|u| and 1−4u². The quadratic launch bracket has extrema bounded using its endpoint distances to zero and the range of u². The derivative of the normalized bracket is at most (2+12|u|)/4. These are the bounds in the verifier.

The program uses Python integers scaled by 2⁴⁰. Each division rounds upward. It iterates from zero until the nine arrays dominate their updates, then checks those inequalities again. Only the final inequalities are needed for the certificate. In particular the verification never uses a field value at a cell center in place of a continuum bound.

To see why this suffices, iterate the positive expressions without rounding from zero. Every finite iterate is dominated after grouping by the verified arrays, by monotonicity. Each fixed coefficient becomes available after finitely many iterations by the order of evaluation above. Therefore all partial sums obey the bounds and so do their limits. The series converge absolutely for |λ|<1/16 and can be substituted into the characteristic integral equations. Uniqueness on the bounded rectangle follows by successive local contractions for the bounded fields and their characteristic velocities. Equivalently the first-order system in [the wave construction](TRAVELLING.md) gives the same solution. The bounds include both multipliers' time derivatives, so the load remains controlled.

On the diagonal y=4−s the coefficient in d at entry k must be multiplied by λᵏ⁺¹ to bound the physical tail of p₂. At n=16 the integer tests give the following rounded-up bounds.

| Terms retained through | Maximum omitted signal |
|---|---:|
| ε⁴ | 4.3 × 10⁻⁶ ε⁶ |
| ε⁶ | 1.25 × 10⁻⁷ ε⁸ |

## Moving from signal to integer

By the [explicit fourth-order term](MOMENTS.md) the error in X before the omitted terms is −ε² ad(M²+N₂²)/96, with M,N₂ the gate integrals. Both have magnitude at most 2/15. The other raw readings Y and Z have no fourth-order bias after normalization. In the final rows the error from X is multiplied by at most 385. The absolute weight sum in each row is below 4.4 × 10⁹ N²/ε⁴ for 0<ε≤1, by direct inversion. Combining these bounds gives

    error ≤ N² ε² [385(2/15)²/48 + (4.4 × 10⁹)(4.3 × 10⁻⁶)].

This gives the stated guarantee. It relies on the exact input shapes and sensor locations. Use the [sharper bound](SIXTH.md) for subsequent tests.
