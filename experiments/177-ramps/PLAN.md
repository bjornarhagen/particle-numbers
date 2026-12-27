# 177 · Can scalar responses reveal arbitrary winding?

[175](../175-modes/) tests three preparations and a reading at one site on a uniform twist. For an arbitrary field even exact measurements there can fail. Here give up the single site, keep the number of preparations independent of ring length, and use only scalar readings after each intervention.

The task is to read **current** winding. This is an active experiment. It requires preparing phase-shifted copies of a state, with access to every site, known orientation and calibrated rotations. Passive magnitudes cannot in general distinguish a field from its complex conjugate. No claim here reconstructs future turns from binary marks or a short history.

## The continuum

At any nonzero smooth checkpoint write u=r exp(iθ), with local phase θ. Rotate both u and u_t through ±f(x), where exp(if) is smooth and periodic. At that instant r, r_t and θ_t agree in the two experiments. In our wave equation

    r_tt+γr_t = r_xx+r θ_t²−r θ_x²+(1−r²)r.

Thus the difference between the two radial accelerations satisfies

    D_f = (r_tt)₋−(r_tt)₊ = 4r θ_x f′.

For q=2π/L take f=qx. These two preparations shift winding by −1 and +1. The winding of the source profile is

    W = ∫ D_f/(8πqr) dx.

If one instead requires all preparations to have the original winding, use both f=sin(qx) and f=cos(qx). In the same formula replace D_f by cos(qx) D_sin−sin(qx) D_cos. This uses four launches. Both identities are exact at the instant of preparation. Estimating an acceleration from separated noisy times poses an additional problem.

There is a useful noise bound for the two-ramp experiment. Suppose r is exact with minimum r_min>0, and each measured acceleration is within ε of its true value. Then the winding error is bounded by Lε/(4πq r_min). The bound is strict enough for rounding whenever ε<q² r_min.

## The finite polygon

Fix any n≥5. Require the polygon connecting successive complex samples to avoid the origin, including all its edges. Normalize each site by its positive radius, writing v_j=u_j/|u_j|. This does not move an edge across the origin since the directions of its two endpoints stay fixed. Define

    E_j = conjugate(v_j) v_{j+1},         W = Σ_j Arg E_j /(2π).

Each E_j has modulus one and avoids −1. The argument takes values strictly between −π and π.

For five distinct integers k modulo n prepare w_j=exp(i t j) v_j with t=2πk/n. These are probes of a stored normalized displacement. Put the previous layer equal to the prepared current layer. Use one [115 tick](../115-protect/PLAN.md#the-recurrence) with h=1/16, d=1/40, γ=3/50, g=γd/2. Since |w_j|=1, the nonlinear force vanishes at this tick. Write τ=d²/[h²(1+g)], A=1−2τ. The updated field at j, divided by exp(i t j), is

    A v_j + τ exp(i t)v_{j+1} + τ exp(−i t)v_{j−1}.

Only its **squared radius** is observed. As a function of t that intensity is a trigonometric polynomial with harmonics −2 through 2. If c_l is the coefficient of exp(i l t), direct expansion gives

    c₀ = A²+2τ²,
    c₁ = Aτ (E_j+E_{j−1}),
    c₂ = τ² E_j E_{j−1}.

Five distinct angles determine the coefficients. Multiplying by exp(2i t) turns the interpolation into a polynomial of degree at most four. From the sum and product obtain the unordered pair of incident edge directions as roots of

    z²−S z+P = 0,        S=c₁/(Aτ),   P=c₂/τ².

Adding both principal arguments over all sites counts each edge twice. Divide by 4π to get W. Sorting the roots into a common orientation along the ring is unnecessary.

### Four suffice if calibrated

The constant coefficient is known. Set K=floor(n/5), k=aK. The matrix for a=0,1,2,3, columns l=−2,−1,1,2, consists of powers 0 to 3 of the numbers exp(2πi l K/n). They are distinct because n/gcd(n,K)≥5. Hence subtraction of c₀ and inversion of this Vandermonde matrix recovers all four unknown coefficients. With a fifth ramp a=4, recover c₀ too. If there is an unknown common positive intensity gain, the ratio of the measured c₀ to the prescribed value reveals it in the five-ramp protocol. No claim about the minimum possible number of preparations is made.

Dropping the second harmonic from the decoder loses information. When n is divisible by eight, prescribe E_j=(−1)^j exp(iπ/4) or its conjugate. The product over a full ring equals one in both cases, so these edge lists come from actual unit polygons. All first coefficients vanish. Yet the sums of the principal arguments give −n/8 and +n/8. The second coefficients differ by a sign.

## A bound for calibrated measurement errors

Allow an independent error at most ε in each measured intensity. For the inverse interpolation matrix let B_l be the sum of the absolute values in row l. In the four-ramp case c₀ is assumed exact. In the five-ramp case use known unit gain here. With hats for the estimates,

    |S−Ŝ| ≤ s = ε B₁/(Aτ),       |P−P̂| ≤ p = ε B₂/τ².

Put R=√[p+s max(1,|z₁|,|z₂|)] at each site, where z₁,z₂ are the two estimated roots. Each true root e has |(e−z₁)(e−z₂)|≤s+p. Conversely, substituting an estimated root z into the true polynomial gives absolute value at most s|z|+p. Thus each root on either side lies within R of at least one on the other.

There are only two on each side, counted with multiplicity. No isolated vertex in this two-by-two matching problem implies a perfect matching. Require R<1 and both closed disks of radius R about the estimates to avoid the nonpositive real axis. Every matched argument then changes by strictly less than π/2 with no branch crossing. Their sum changes by strictly less than π. It is therefore controlled by the product. For p<1 the product estimate lies in a disk of radius p about a unit point, giving angular error at most arcsin p. The winding computed from the paired estimated angles has error at most

    n arcsin(p)/(4π).

If all local tests pass and this bound is below 1/2, nearest-integer rounding recovers W. The proof concerns exact arithmetic with bounded intensity errors. Floating-point demos of the bound are diagnostics. They do not enclose floating-point roundoff in the linear solvers or roots.

No positive uniform noise threshold covers every nonvanishing polygon. Fix n=32 and v₀=1. For l=1,…,31 use v_l=exp(iπ[1+(l−1)/31]), except v₁=−exp(±iδ) with 0<δ<π/31. The first edge approaches the cut from opposite sides. The plus polygon has W=0, the minus polygon W=1. All updates are convex averages of three modulated unit samples. Each output changes by at most 2δ between the polygons and its squared radius by at most 4δ. A common midpoint observation is consistent with both for ε=2δ.

## Tests and ways to fail

* In `continuum.csv` use L=8π, γ=1/2, q=2π/L, y=qx, with r=1+cos(3y)/5, θ=my+sin(2y), r_t=sin y/5 and θ_t=cos(3y)/7. Take m=0,±1,±3,±137. Evaluate the physical accelerations on 1024 equally spaced points for both protocols. Predict exact m from the periodic average within 10⁻⁸, including the signs. For the ramps test worst signed, spatially constant errors ±ε in the two accelerations with opposite signs, at ε=q²(4/5) times .99 and 2. Predict recovery at the lower value and loss by rounding at the higher. Repeat both overall signs.

* In `grid.csv` test the calibrated four and five ramps. For n=32,137,576,1152 use unit twists m=0,±1 and the above variable-radius profile at m=±3. Include the two alternating edge lists at n=32,576,1152. Add the two [160 checkpoints](../160-binary/trials.csv) on 72 forward blocks for case 156 at M=1,2 and time 24. Recompute the fields from the [160 mask](../160-binary/masks.csv), check their recorded polygon windings and radii, then normalize. Use **only** the measured intensities and known constants for the decoder. Predict exact rounded recovery in every case. Compare against direct winding without normalizing the original polygon.

* In `noise.csv` test each grid case at ε=10⁻¹⁰,10⁻⁸,10⁻⁶,10⁻⁴,10⁻³. Add ε times (−1)^(j+a) at site j in ramp a and repeat with all signs reversed. Record estimated W, worst R, minimum distance to the cut after subtracting R, product bound and whether the sufficient conditions hold. Predict all protected through 10⁻⁶ and at least one lost guarantee at 10⁻³. Test actual misreads separately.

* In `controls.csv` check the vanished first harmonic and opposite second coefficients on the alternating edge lists. At n=32 test a common intensity gain of three on both alternating signals and both variable-radius signals. Use five ramps to recover this gain and then W. Exchange the signs of all five ramps and predict sign reversal at the decoder when its labels are unchanged. Finally test the near-cut pair at δ=10⁻⁹. Require the predicted opposite-side winding values and intensity differences below 4δ for both calibrated protocols. The ambiguity at ε=2δ is independent of the chosen decoder.

The second implementation should derive the measurements independently and compute the coefficients by a different interpolation. Keep mismatches, failures of the error test and actual errors separate. No phase or edge-product data may be fed into the decoder.
