# How the continuous gates work

[Report](README.md) · [Main equations](fused.py) · [Other designs](model.py) · [Continuous-space test](continuum.py)

All angles below are in turns unless explicitly given in radians. A complex number is an arrow with two real components. Multiplication adds angles and multiplies lengths. An overbar or a star means complex conjugation. The proofs use angles to describe what the arrows do. The gate equations never extract them.

## 1. What is supplied

Each port is a cyclic list of N nonzero complex samples with oriented neighboring connections. Connect tips by straight edges, including the last to the first. The bit is the winding of this polygon, promised to be 0 or 1. Every short edge turn is at most .49 in magnitude. Use independently prepared wires of the same N. Nothing assumes the two starting phases match or that the turns are spread uniformly.

These are the earlier wave logic assumptions at N=256. We also study N=3, the minimum for an unambiguous one-turn polygon. A one- or two-edge closed polygon cannot enclose zero. There is no universal way to reduce arbitrary 256-sample data to just three selected samples. A full turn can live entirely between retained points. The long tests use every edge.

Write E(t)=exp(2πit). For a given nonzero sample z, define U₀(z)=z/|z|. Let the short phase steps on the two ports be xⱼ,yⱼ, with sums a,b. Their adjacent unit ratios are E(xⱼ), E(yⱼ). The local device sees the complex ratios, never the numbers xⱼ,yⱼ.

## 2. Two local averages and one product

At each pair of neighboring sites use the following fixed wiring. Indices wrap for sensing edges.

    Lⱼ = U₀(1 + U₀(Xⱼ)* U₀(Xⱼ₊₁))
    Hⱼ = U₀(1 + U₀(Yⱼ)* U₀(Yⱼ₊₁))
    Cⱼ = U₀(Lⱼ + Hⱼ)
    P₀ = 1
    Pⱼ₊₁ = Pⱼ Cⱼ

Here the star on the first factor is conjugation. The last two lines describe equilibrium along a directed path that visits all edges once. The link from the last input sample back to the first matters. A separate terminal receives P=P_N. The only coupling between the two ports before the product is vector addition and gain restoration at each edge.

For |x|<1/2,

    1 + E(x) = 2 cos(πx) E(x/2).

The real multiplier is positive, so Lⱼ=E(xⱼ/2) and Hⱼ=E(yⱼ/2). Another sum gives

    Lⱼ + Hⱼ = 2 cos(π(xⱼ−yⱼ)/2) E((xⱼ+yⱼ)/4).

The second cosine is positive too. Thus Cⱼ=E((xⱼ+yⱼ)/4). The product telescopes in angle to

    P = E((a+b)/4).

This calculation explains exactly where a short-turn convention enters. Two arrows add along the short bisector when they are not opposite. There is no decision about which side of a fixed ray an arrow lies on. At an antipodal pair the sum vanishes. The circuit cannot resolve a hidden turn or continue a unique bisector through that point. A restriction on the waveform did real work.

The order of pairing corresponding input edges is immaterial at ideal equilibrium. All pairs satisfy the bound and the sum is unchanged. A cyclic shift of either input therefore works. A reversed traversal changes a signed winding. A static change of the complex phase on either input cancels. There is a marked start for the product, a traversal orientation, and a fixed relative reference at the output.

## 3. Why a triangle computes NAND

Set R=E(α). Use one driven vertex and two fixed vertices. The output in order is

    W = (1, R conjugate(P), conjugate(R)).

For longer wires, sites 3 through N−1 are fixed at 1. The first three edges include the return to 1. The added sites do not change the winding. No image of the inputs or table of four output waves is stored.

Choose α=5/12, or 150°. A full turn is 12 units in this table.

| a+b | Angle of middle vertex | Three successive short turns | Sum |
| ---: | ---: | --- | ---: |
| 0 | 5 | 5, 2, 5 | 12 |
| 1 | 2 | 2, 5, 5 | 12 |
| 2 | −1 | −1, −4, 5 | 0 |

Only two one bits produce winding zero. The next gate consumes W directly using section 2. An observer scoring the final triangle can sum three signed turns or check whether the oriented triangle surrounds zero. The two tasks are distinct.

**How much was designed in?** In the range 0<α<1/2, write the moving angle as α−(a+b)/4. The first and closing steps are already short. The middle step before wrapping is −2α+(a+b)/4. It needs one positive turn added exactly when it is below −1/2. Hence the output winds once if α>1/4+(a+b)/8. At equality the edge passes through zero. The entire open interval (3/8,1/2) implements NAND. Requiring also the .49 transfer promise narrows it to [.38,.49]. The range (1/4,3/8) gives NOR. This is a designed geometric decision boundary. No run-time comparison implements that inequality.

For NAND, the largest absolute short step over the three inputs is max(α,1.25−2α) on this interval. It is minimized by α=5/12. This choice follows from the margin, with no fit to labelled trials. The closest ideal chord comes within sin(π/12) ≈ .258819 of zero. The vertices are unit length. If all vertices have complex error ≤e<1, every chord moves by at most e and each vertex angle changes by at most arcsin(e)/(2π). Thus

    minimum chord radius ≥ sin(π/12) − e
    maximum short step ≤ 5/12 + arcsin(e)/π

whenever the perturbation remains in these margins. These bounds also apply to the extra constant sites.

## 4. Polynomial local equations with no switching rule

In the ODE implementation replace each normalizer by a real cell r and a complex cell u. With complex drive z they obey

    r' = k₁ (|z|² + d² − r²)
    u' = k₂ (z − r u).

Here |z|² is a sum of two squares. d≥0 is a fixed floor. The positive rates can differ between cells. All r start nonnegative. That half-line is invariant since the derivative at zero is nonnegative. Complex states can start at arbitrary finite values. Each product cell obeys

    Pⱼ₊₁' = kⱼ (Cⱼ Pⱼ − Pⱼ₊₁).

The boundary P₀=1 stays fixed. The output connection is a fixed conjugation and rotation. It is instantaneous in this model. A further leaky copy would preserve the limit and add delay. The system in [fused.py](fused.py) is polynomial in real components. It has no division, square root, phase function, modulo, comparison, threshold switch, state reset or data-dependent update order. The separate steady solver evaluates the fixed points by square roots and division.

**Why it settles.** Suppose z(t) tends to z∞ and λ=√(|z∞|²+d²)>0. Eventually its squared drive lies between (λ−ε)² and (λ+ε)² for every sufficiently small ε>0. The positive scalar flows at these two constant drives converge to λ−ε and λ+ε. They squeeze r to λ. For u, the error from z∞/λ has eventually positive damping bounded below and a forcing tending to zero. Integrating that linear equation gives convergence. Thus the limiting normalizer is

    U_d(z) = z / √(|z|²+d²).

At d=0 all stationary drives in section 2 are nonzero on the promise. At d>0 even a zero drive has a well-defined limit. The feed-forward chain of normalizers and damped products gives the asserted stationary output by induction. For finite time, bounded input on a compact time interval bounds r, then u, then each following cell. A temporary zero during an input change causes no singular division in the equations. The argument extends to any finite acyclic connection whose final input drives are valid. It does not cover arbitrary feedback.

A different input can take over without reinitialization. This requires active damping, fixed sources, and enough time after the last change. With d=0 there is no uniform settling deadline on arbitrary amplitudes. For example a tiny constant drive of magnitude ε with r(0)=ε and u(0)=0 reaches a fraction 1−exp(−k₂ ε t) of its final amplitude. Also, a local chain carries information over N sites. The equations have no ready signal. The finite Euler steps used to approximate them are an external numerical choice. They are not a stability proof for a particular digital implementation or an input-dependent read clock.

## 5. A quantitative reuse guarantee with errors

The exact stationary construction accepts arbitrarily small nonzero samples. The following separate guarantee requires every input magnitude ≥.5. Assume the .49 step bound. Allow floor d, complex additive error ≤.0001 in each stationary product assignment, and ≤.05 per output vertex including all remaining output, transfer and settling error. These are errors in the specified values. This is not a bound on arbitrary time-varying noise on every internal coefficient.

At a vertex, |U_d(z)−U₀(z)| ≤ d²/(2|z|²) ≤ 2d². The two ideal sums in section 2 have magnitude at least m=2 cos(.49π)≈.06282. If each source is within h of ideal and has magnitude ≤1, its pair product or pair sum has error ≤2h. For 2h<m, the resulting normalized error is bounded by

    F(h) = 4h/m + d² / (2(m−2h)²).

Indeed the ordinary normalization map changes by at most twice the drive perturbation divided by the ideal magnitude. The remaining term bounds the loss from the floor at the perturbed magnitude. Set h₀=2d², h₁=F(h₀), h₂=F(h₁). The product error grows by at most h₂+.0001 per edge because |U_d|≤1. The total vertex error relative to an ideal answer is bounded by

    e = N(h₂+.0001)+.05.

| N | d | h₂ below | e below | Remaining chord radius above | Largest step below |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | .001 | .016306 | .09922 | .1596 | .4484 |
| 256 | .0001 | .0001631 | .11734 | .1414 | .4542 |

The resulting amplitudes exceed .88 and all steps stay under .49. The output satisfies the same contract including the .5 lower amplitude limit. Induction allows any finite depth at equilibrium under this error model. Without the input magnitude limit, a fixed positive floor can dominate the signal. Even with valid input, ignoring gain can leave the correct turn on a nearly invisible arrow.

For a finite example, take opposite local excursions (.49,−.49,0) and (−.49,.49,0), both winding zero. Replacing the last normalization by division by two leaves the moving tip with magnitude cos²(.49π)≈.00098664. Adding .002 to its real component loses the turn. The same absolute error is harmless with restoration.

## 6. Two earlier designs and their hidden costs

**Separate parity.** Multiply the first bisectors on each wire separately. The terminal products are A=(−1)^a and B=(−1)^b. Drive a real cell by

    s' = k (−β − Re(A+B) − s).

The output (1,s+i,s−i) winds once for s<0 and zero times for s>0. At β=1 the stationary values are −3,−1,1 for input sums 0,1,2. The valid NAND interval for winding alone is 0<β<2. This is a simple analog biased sum with the decision in the output geometry. Each port has already yielded its parity. The model discards signs of winding, and changing the magnitude from zero to two turns cannot be detected. A small |s| can preserve the answer and violate the next stage's angular margin. For β=.01 and a mixed pair, the largest step is .496817. A .02 real perturbation changes the bit.

**Separate eighth-turn phases.** Normalize 1 plus each first bisector twice more, giving terminal phases E(a/8),E(b/8). Form Q=E(7/16−(a+b)/8) by multiplication and conjugation. The three sites (1,Q,Q²) work. The first two steps are both 7/16, 5/16 or 3/16. The closing step changes the winding from one to zero at the last value. There is no real projection of the product. The price is extra normalizers, two separate global summaries and a calibrated reference. The mixed design instead combines the inputs before any full lap and uses just one variable output vertex.

## 7. What survives for signed arithmetic

For |a|,|b|≤3 take eight samples on each port. The mixed Cⱼ of section 2 has centered step (xⱼ+yⱼ)/4 in [−.245,.245]. One more U₀(1+Cⱼ) halves it. The final product is Q=E((a+b)/8). Conjugating the second input before mixing gives E((a−b)/8). A directed copy line for Q alongside an output line writes W₀=1 and Wⱼ=Q Wⱼ₋₁. The copy line and multipliers can use the same damped equations. The stationary evaluator in [fused.py](fused.py) and [model.py](model.py) broadcasts Q and takes cumulative products. No transient study is claimed for this arithmetic variant.

When the true result lies in −3…3, every edge of W, including the last, has exactly the desired short increment divided by eight. The winding is the ordinary signed sum or difference. At ±4 opposite samples make the output ambiguous. Beyond that, different integers can have the same phase. The mechanism adds turns modulo eight internally. Further halvings and a longer output can widen the range. There is no inference here about multiplication of arbitrary winding labels or unrestricted integers.

## 8. An obstruction for purely pointwise continuous gates

Suppose a continuous-space gate at position t uses only t and the two local unit directions. It applies a continuous rule G(t,X(t),Y(t)) and always gives a nonzero continuous output for all allowed input wires. Assume all constant phases are allowed as zero-bit inputs. For any t and any pair of directions those constants can supply that pair. Hence G never vanishes anywhere on the product of the three circles.

Normalize G. On the unwrapped real coordinates (t,x,y), choose a continuous lifted phase. One elementary construction follows the phase continuously along a path from the origin. Any two paths with the same endpoints deform into one another in real three-space. Their possible whole-turn difference is integer and continuous throughout that deformation, so it is zero. Each coordinate shift by one changes the lift by a continuous integer, hence by a fixed integer. Call these integers k,p,q. Along a full input lap the output winding must then be

    k + p a + q b.

NAND would force k=1, p=q=0 from 00, 10 and 01, contradicting 11. This result covers continuous pointwise rules including fixed spatial masks. It does not forbid neighbor-dependent dynamics, discrete polygon samples, port restrictions or singular outputs. The successful model uses neighbors and a full path. A second elementary obstruction applies even to those models. During any continuous change of winding the interpolated output must pass through zero somewhere. Requiring an always valid bit while it changes is impossible. An individual sampled tip need not vanish.

## 9. Separate extension to continuous space

This version changes the sensor. It assumes continuous piecewise smooth wires along a unit interval with endpoints joined, finite spatial variation, a spatial derivative available locally, and a transport line cut at a fixed mark. Linear interpolation supplies a specific continuous wire for sampled data. Write

    J_d(Z) = Im(conjugate(Z) ∂ₓZ) / (|Z|²+d²)
    ∂ₜP + v ∂ₓP = (i v/4) [J_d(X)+J_d(Y)] P
    P(0,t)=1,   v>0.

This equation is local and continuously driven. The gain needs division here. For d>0 it is smooth in components and their derivatives even at zeros. For d=0 the exact formula needs nonvanishing wires. At a held input the value at x=1 after one transit is

    P(1) = exp((i/4) ∫₀¹ [J_d(X)+J_d(Y)] dx).

Follow a point moving at speed v and integrate its scalar linear evolution to obtain this identity. Distinct positive stationary transport speeds along the line also work if they multiply both right-hand side and transport as shown. The transit time then changes. No timing appears in the steady answer.

For Z=r exp(iφ), with φ measured in radians, J₀=∂ₓφ. This recovers E((a+b)/4) with no angle extraction, but the local current and transport explicitly integrate phase change. The device contains a distributed winding measurement. The initial condition is flushed through an open boundary. This is an active directed path. A closed undriven ring is a different model.

An actual continuous output can be written by clamping three equally spaced points of a second loop to 1, R conjugate(P(1)), conjugate(R). On each arc let ∂ₜW=κ ∂ₓₓW with κ>0. For settled contacts the stationary solution is the straight segment between the two endpoints. Subtracting that solution leaves the zero-boundary heat equation, whose sine modes decay at rates κ(mπ/length)² for positive integers m. Thus it reproduces the same triangle as a field. It is also possible to use more fixed +1 sites. The next transport line can then use this entire field. During motion the contacts may change, and the exact d=0 law is unsafe through zeros. We tested stationary quadrature only for this model. The driven switching trials were on the polynomial lattice.

**Precision.** For a nonzero held wire with amplitude at least r₀ throughout, let V be the total absolute angular change in turns. The floor multiplies the true angular current by r²/(r²+d²). The terminal phase error in turns is bounded by

    (V_X+V_Y) d² / [4(r₀²+d²)].

For the polygon promise with sample magnitude ≥.5, each chord projects onto its angular bisector by at least .5 cos(.49π). This is a lower bound r₀ for the entire segment. The angle is monotone along a segment since the imaginary cross product with its fixed tangent is constant. Hence V≤.49N. At N=3,d=.001 the terminal complex error is at most .01865. At N=256,d=.0001 it is below .01598. Both leave room for .05 output error as in section 5. These bounds concern exact transport on the interpolated field. They exclude spatial discretization error.

**Failure without a variation bound.** Take a zero-turn smooth wire with a million forward circular turns at radius one and a million backward turns at radius two, joined by radial pieces. Parameterize each piece to stop smoothly at the joins. With d=.001 its weighted turn sum becomes approximately −.75, since it is

    10⁶ [1/(1+d²) − 4/(4+d²)].

A constant second port gives an output with winding zero, where NAND requires one. This counterexample uses no weak input and lies outside the fixed polygon variation bound. Increasing resolution is a separate issue from gain regularization.

The simulation in [continuum.py](continuum.py) integrates each straight segment by midpoint panels. Each panel contributes a local complex rotation using its derivative, value, and fixed panel width. The implementation combines the two commuting scalar products at the end for convenience. The equation permits multiplying both at each position. The numerical method has no access to an angle unwrap.
