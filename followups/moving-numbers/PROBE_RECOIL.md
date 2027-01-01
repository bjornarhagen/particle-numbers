# A displaced detector changes the orbit

Experimental · [Ideal divider](LOCAL_DIVIDER.md) · [Derivative integral](probe_recoil.py) · [Independent trajectories](recoil_trajectories.py)

**A small offset in the detector position changes both the reading and the final state to first order.** For launch speed D=0.25 and hidden value b=7 the local derivative of the reading is about 23.61. Opposite offsets cancel the leading reading error in an average, while each oscillator still needs a reset.

Use the [local divider](LOCAL_DIVIDER.md) and hold Q=e during the pass. Use primes for derivatives in local time. Hamilton's equations give

    x″=−ω²x−e k(x)y′,      y″=−ω²y+e k(x)x′,
    P′=k(x)y x′.

The extra forces cancel in the work rate. That does not imply the trajectory is unchanged. Start at the origin with velocities D,bD. Require D>1.5ω so the first crossing ends before the turning point, with slack.

## The reading changes even at b=0

At zero offset let x₀(t)=D sin(ωt)/ω. Differentiate in e at zero. The first position variations satisfy δx=−b δy and

    δy(t)=∫ from 0 to t of sin(ω(t−r))/ω · k(x₀(r)) x₀′(r) dr.

On a full outward crossing P is a spatial integral of y against k. At fixed x the variation in y is δy−bδx=(1+b²)δy. Thus at the fixed quarter period

    ∂P/∂e = (1+b²) ∫∫ over z<x of k(x) k(z)
              [x C(z)−z C(x)]/D dz dx,
    C(x)=√(1−(ωx/D)²).

The integration uses 0.5≤z<x≤1.5. This is strictly positive. For angles A=arcsin(ωx/D) and B=arcsin(ωz/D), the bracket divided by x−z equals cos((A−B)/2)/cos((A+B)/2), between one and 1/C(1.5).

The remaining triangular integral of k(x)k(z)(x−z) is ∫ F(t)(1−F(t))dt, using the length between the two points. F is the cumulative detector profile, 10h³−15h⁴+6h⁵ inside, with h=t−1/2. The integral equals 25/231. Thus the derivative lies between

    (25/231)(1+b²)/D    and    (25/231)(1+b²)/√(D²−(1.5ω)²).

The rational constant comes from the chosen profile. A different normalized response changes this integral.

## Why a full period does not clean up the mistake

At T=2π/ω the sine in δy(T) weights x₀ on both crossings equally, so the signed contributions cancel. The cosine in δy′(T) changes sign on return and so does the velocity. The two contributions now add to 2∫ k(x) C(x) dx>0. The returning vertical momentum has an unavoidable first-order error for this passive orbit.

In two trials with offsets ±0.001, D=0.25 and b=7 the averaged probe error is about 0.000568. At offsets ±0.0005 it is about 0.000142. The quadratic behavior follows from smooth dependence across transverse crossings, treating the polynomial interior and free regions separately. Symmetric offsets and averaging cost resources. A common offset can instead cancel exactly in a differential detector using Q₁−Q₂ in the Hamiltonian and reading (P₁−P₂)/2. This changes both physical probes and still requires equal initial positions. Independent mismatches remain visible.
