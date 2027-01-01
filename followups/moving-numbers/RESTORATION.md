# Restoring the senders while reading a product

Experimental · [Current system](CURRENTS.md) · [Turning a probe](LOOPS.md) · [Bounds](restoration.py) · [Rotation and window checks](restoration_check.py)

**Both senders can have zero net vector area before and after the operation. A third pulse also has zero area. A reader of two parts of that pulse can recover a signed product.** The interaction is reversible in the sense that the two sender profiles emerge unchanged after the complete third pulse. The reader needs timing, two signed integrals and nonlinear preparation. This is a different model from the spring experiment.

## Independent launches

Use the current equations R_y=L_s=R×L. Send a right-moving probe f(s)e₁ with three smooth lobes of signed areas δ, −2δ, δ. Write z=∫₀ˢ f. By the [change of variables](CURRENTS.md), R=f U(z,y), L=V(z,y), with

    U_y = V_z = U × V,   U(z,0)=e₁,   V(0,y)=ℓ(y).

The final z is zero, so the complete opposing stream is restored. The full probe integral is zero too. At z=0 the equation for U is exactly a rotation driven by the original ℓ. A left lobe along axis n of signed area a turns U about n by −a in the right-hand convention.

The left stream contains two separate blocks. To produce a positive turn θ about n perpendicular to e₁, send four consecutive lobes with vector areas

    π e₁,   (θ/2)n,   −π e₁,   −(θ/2)n.

The two half turns reverse n under conjugation, so the two remaining rotations add. For signed integers a,b of magnitude at most N≥1 use axis e₃ and θ=arccos(a/N) in the first block, then e₂ and θ=arccos(b/N) in the second. The first leaves the third component zero. The second therefore makes U(0,Y)·e₁ exactly ab/N² at the far edge Y. No sender uses the other's input. The total absolute left area M is at most 6π<19.

## A finite measurement

On the middle lobe let B(r) be the signed outgoing e₁ integral between the incoming area marks z=r and z=−r. These marks depend only on the probe. Let A(r)=−B(r)/(2r). It is the symmetric mean of U(z,Y)·e₁ over [−r,r].

    δ = 1/(16√N)
    read N² [4 A(δ/2) − A(δ)] / 3, then round once.

This particular extrapolation cancels the second derivative. The sign in A matters because the middle lobe runs backwards. The control with no turns gives N² for every pair. Observing the entire signed probe instead gives zero.

## Error budget

Put m=∫₀ʸ|ℓ|. Bound the magnitudes of the jth z derivatives of U,V by dⱼ(m), |ℓ| vⱼ(m) respectively. At j=0 both bounds are one after removing the factor |ℓ| from V. Successive differentiation gives the following sufficient polynomials for j≥1.

    vⱼ = Σᵢ₌₀…ⱼ₋₁ binom(j−1,i) dᵢ vⱼ₋₁₋ᵢ
    dⱼ′ = Σᵢ₌₀…ⱼ₋₁ binom(j,i) dᵢ vⱼ₋ᵢ,    dⱼ(0)=0.

In the second equation the omitted highest derivative rotates about V and cannot increase the norm. These derivatives exist for the smooth pulses used here by successive differentiation of the integral equations. The [exact calculation](restoration.py) gives d₄(19)=3391652/3.

Taylor expansion through degree three bounds each mean's remainder by d₄(19) r⁴/120. The two means combined have error at most d₄(19) δ⁴/288. Multiplication by N² leaves less than 0.06. Absolute error in each of the two raw B readings of at most 1/(64 N^(5/2)) contributes at most 0.375, even with correlated errors. This suffices to round correctly. The bound assumes exact launch angles, timing and passive observation. A sensor that disturbs the wave would need a separate model.

The full sender restoration follows from retracing the probe. The multiplication follows from two chosen axes and the inverse cosines. The constant π is the rotation angle for axis reversal in radians. None of these mechanisms requires changing ordinary arithmetic.
