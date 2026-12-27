# 221 · A backward wave for the limiting RMS cost

[217](../217-variational/) turns the cost of a deep negative excursion into a linear optimization on the unchanged [156 wave](../156-persist/). Its first bounds on the RMS cost differed by a factor of over 4,000. Here we try to compute the entire response to an arbitrary RMS perturbation by three waves run backward from the crossing. The test concerns σ=0 only.

## Predictions and calibration

Predict **1.04 < C₀ < 1.14** for the limiting peak times RMS tolerance in 217, with 4.7 < S₀ < 5.1. Also predict that ignoring the zero-slope constraint overstates the response by a factor exceeding four. Check the two earlier directions from [199](../199-imaginary/) as independent sign and scaling tests. If the narrow numerical forecast fails, report any wider rigorous bounds that still follow. No bound on resolution of the winding sequence follows.

A binary64 pilot used T=4.8707084491, k=−.5438567, s=.120193871, d=exp(−T/4), and evaluated the 156 reference on the uniform characteristic triangle below, using 64,128,256 subdivisions per edge. It integrated both boundary derivatives and each cell's mixed derivative by trapezoidal sums, solving for the last corner of each cell. Trapezoidal integration of P,Z and the initial-line inner products gave approximate RMS costs 1.07358, 1.08404 and 1.08670. At 256 the estimates of the unrestricted and restricted response norms were about 21.44 and 4.887. Truncating the half-order dual series at modes 16,32,64 gave approximate costs 1.779,1.711,1.694 on the finest grid. The pilot selected numerical targets only. We will not treat any of those sums as error bounds or make a half-order numerical claim here.

## The three linear responses

Use the real two-component convention for complex fields and exactly the notation T,v,k,s,d,P,J,ξ,p of [217](../217-variational/PLAN.md#two-responses-of-the-unchanged-wave). In particular p is real, the tangent velocity change is i p and

    ξ_tt + 2α ξ_t = ξ_xx + Df(u) ξ,   ξ(0,x)=0,    ξ_t(0,x)=i p(x),
    α=1/4,       f(u)=(1−|u|²)u,     x modulo 8π.

Define A(u)=α²+Df(u) as a symmetric real matrix, with u=r+i y,

    A = [17/16−3r²−y²      −2r y     ]
        [   −2r y       17/16−r²−3y² ].

On the right incoming ray (t,T−t) put Z=−4∫₀ᵀ Im(u u_x) dt as in 217. For each tangent let

    X=Im ξ(T,0),   Y=Re ξ_x(T,0),
    U=∫₀ᵀ Σ_± DJ(u)[ξ](t,±(T−t)) dt.

Here X is the **field value**, so the position response called X(p) in 217 equals −X/s. The two responses for the optimization are

    B=Y−(k/s)X,       I=U−(Z/s)X.

These formulas hold also for noneven p since the odd part of p contributes zero. We seek the norm of I restricted to B=0 under the normalized RMS norm. Equivalently

    S₀ = min_β ‖I+βB‖,      C₀ = |4k−2Ps|/(d S₀),

where functional norms are suprema over real inputs of RMS at most one. Indeed the norm of the part of the representing vector perpendicular to B is the norm of the restriction. Smooth inputs suffice by the density and slope correction of 217.

## Characteristic coordinates and Green's identity

Use an exactly dyadic nominal time D obtained by rounding 4.8707084491 down at spacing 2⁻⁴⁰. By 183, λ=T/D has |λ−1|<3·10⁻¹¹. Use the fixed triangle

    a,b≥0,      a+b≤D,     t=λ(D−a−b),    x=λ(b−a).

Define ζ(a,b)=exp(αt) ξ(t,x). Then ζ_ab=λ² A(u)ζ. On the diagonal a+b=D we have ζ=0 and both first derivatives equal −λ i p(x). Put x₀=b−a there. The triangle lies inside one copy of the circle because 2T<8π.

Each response has the form

    c·ζ(0,0) + ∫₀ᴰ L₊(b)·ζ(0,b) db + ∫₀ᴰ L₋(a)·ζ(a,0) da.

For X, c=(0,d) and both edge terms vanish. For Y,U let c=0 and take

    Y     L₊= λ d A(u)_{1,:}/2,       L₋=−λ d A(u)_{1,:}/2,
    U     L₊= λ exp(−αt)(−2y,−2r),    L₋= λ exp(−αt)(−2y,−2r).

Each expression uses the field on its own edge. For Y use the differentiated tangent integral equation. The two endpoint sources enter as a difference, with factor exp(−αT)/2, and the free derivative is imaginary. On reflection u is conjugated. Thus L₋ is L₊ with the real component negated for both responses.

Seek a real two-component continuous piecewise polynomial R with

    R(0,0)≈c,   R_b(0,b)≈L₊,   R_a(a,0)≈L₋,    R_ab≈λ² A(u) R.

The approximation signs will be controlled by residuals. The candidate functional is

    F̂(p) = λ/2 ∫_{−D}ᴰ R₂((D−x₀)/2,(D+x₀)/2) p(λx₀) dx₀.

To verify the sign and factor, integrate R·ζ_ab−R_ab·ζ over the triangle. Its divergence form uses half the vector

    ( R·ζ_b−R_b·ζ,    R·ζ_a−R_a·ζ ).

The diagonal contributes −F̂. Integrating by parts along the two axes gives R(0,0)·ζ(0,0) plus the two edge integrals with the tangential derivatives of R. Internal vertical and horizontal sides cancel because only traces and tangential derivatives enter and R is continuous there. Normal derivatives can jump.

It follows that an absolute functional error bound is the sum of the corner residual times |ζ| there, edge derivative residuals integrated against |ζ|, and the interior integral of |R_ab−λ² A R| |ζ|. This uses **one** tangent estimate and requires no stability assumption for the computed backward waves. For RMS at most one,

    |ζ| ≤ 20 g_j

on each time step j of the second 156 reference. This follows from the shifted energy proof of 156 applied to the exact tangent, with initial norm ≤1 and no source. The coefficient bound uses the verified radius of the unchanged wave. Take g_j from the m=3/2 rows of [217's cone record](../217-variational/cone.csv) and use exp(αT)<4. On a closed cell or edge take the first j≥1 with j/16≥(1+3·10⁻¹¹) times its largest nominal time.

## The reference on each cell

Use 79 intervals on each axis, of lengths

    δ,  1/16 repeated 77 times,  δ,      δ=(D−77/16)/2.

Write a=a_i+h u₁, b=b_j+l u₂ with 0≤u₁,u₂≤1. Keep i,j≥0 with i+j≤78. At equality the diagonal cuts the square at u₁+u₂=1, with h=l. Use only the part inside the triangle, even if a polynomial is built on the entire square.

Pick the 156 polynomial centered in time at the knot t*=n/16 from which that polynomial starts. For cell (0,0) take n=77. Else if i=0 take t*=D−a₁−b_j. If i>0 take t*=D−a_i−b_{j+1}. These are nonnegative knots with n≤77 and

    σ=16(D−a−b−t*) ∈ [−1,1],       w=16(l u₂−h u₁) ∈ [−1,1].

Thus at most one step of backward extension is required. On −1≤σ≤0 the same coefficient sums give |reference|≤6 and ∫sup |residual| dt≤28B₀ from [183](../183-slips/PLAN.md#bounding-the-derivatives-of-the-true-wave), B₀=26·10⁻¹⁵. At t* the true error E and time derivative have bounds 5B₀ and 10⁻¹⁰. Apply the wave integral to exp(α(t−t*)) E going backward at most 1/16 until time zero. With M its maximum on the interval,

    M ≤ 5B₀+(10⁻¹⁰+5αB₀+28B₀)/16 + (149/512) M.

This gives |E|<2·10⁻¹¹ including the conversion back to the original coordinates. The forward error already satisfies this. Changing from nominal to true (t,x) costs at most 1.5·10⁻¹⁰ times the largest bound on |u_t|+|u_x| through the first 78 steps. Use the maximum of 16M₁₀+M₀₁/4+2·10⁻¹⁰ with the unscaled coefficient sums of 183 on those steps.

For a local polynomial W representing u use these deterministic rules. Rounding down means separately in both coordinates. All powers with exponent zero start at one.

1. Form the phasor at angle (b_j−a_i)/4 by its degree-32 complex exponential series rounded down at spacing 2⁻⁹⁶. Its error is below 2⁻⁹⁴ by the Taylor remainder (5/4)³³/33! and component rounding. Form powers through 128 by multiplication by the rounded phasor with the same rounding, and use conjugation for negative powers. Denote these by φ_m. Their errors are below 2⁻⁸⁴ by the recurrence e_{j+1}≤(1+2⁻⁹⁴)e_j+2⁻⁹⁴+2⁻⁹⁵.
2. With true-scale coefficients c_{nm} of that time polynomial, form for n,j=0,…,16

       Σ_m c_{nm} φ_m (i m/64)^j / j!

   rounded down at spacing 2⁻⁸⁸. Multiply by σⁿ wʲ and sum. The error relative to the nominal reference is at most

       Σ_{n,m} |c_{nm}| [ (|m|/64)¹⁷/17! + 8·2⁻⁸⁴ ] + 2·17²·2⁻⁸⁸

   from the exponential series at real arguments, exp(2)<8 and coordinate rounding.
3. Expand the resulting polynomial exactly in u₁,u₂. Drop total degrees above 16, retaining the sum of both absolute component coefficients of every dropped term in the error. Round retained coefficients down at spacing 2⁻⁸⁰, adding 2·153·2⁻⁸⁰. Sum all these allowances including extension and coordinate scaling into E, rounding it upward at spacing 2⁻⁸⁰. Require E<1/100, hence |W|<7 since |u|≤6+5B₀.

Put A₀=A(W), using the complete polynomial through degree 32. Then

    ‖λ² A(u)−A₀‖ ≤ 42 E+149·7·10⁻¹¹,
    ‖λ A(u)−A₀‖ ≤ 42 E+149·3·10⁻¹¹

by 183 on the radius-seven disk. These bounds are only required inside the triangle.

## Construct and check the backward fields

Use both halves of the triangle. Set Q=2⁸⁰, d₀=.29591675057 and require |d−d₀|<2·10⁻¹¹ from 196. Take the nominal apex value c with d replaced by d₀ and components rounded to nearest multiples of 1/Q, ties up. For X use error 2·10⁻¹¹+1/Q multiplied by the corner bound on ζ. For the others take zero exactly.

At a=0 form candidate right-edge data from W restricted to u₁=0 by replacing λ with one, d with d₀ and exp(−αt) with the following polynomial. Compute the degree-32 exponential series at −α(D−b_j) and multiply by (α l)ⁿ/n! for n=0,…,16, rounding each coefficient down at spacing 1/Q. Use the resulting polynomial in u₂. Its error is below 5·10⁻¹¹, including 1.5·10⁻¹⁰/4 for the shift in time, the two Taylor errors and rounding. Hence bounds for the differences of edge derivatives before integration and degree truncation are

    Y     (42 E + 149·5·10⁻¹¹)/2,
    U     2(E+7·8·10⁻¹¹),
    X     0.

For Y use |λ d−d₀|≤5·10⁻¹¹ and d₀<1. For U pair the term E with the unscaled true exponential and the λ−1 term with the true field. For the left edge use the reflection of the right polynomial with negative real component. This is valid by the symmetry of the *true* boundary responses.

For each edge integrate the candidate derivative into the next segment, giving continuity at its near endpoint. Retain degrees 1,…,16, rounding to nearest at spacing 1/Q, ties up. With B_n the candidate vector derivative coefficients before integration, bound the integrated derivative residual on the right by l times the displayed bound plus

    Σ_{j=1}^16 j/Q + l Σ_{n≥16} |B_n|₁.

Here and below |·|₁ sums absolute component values. Use zero error for the exact zero derivative at X. Apply the same bounds on the left with reflected cells. Use also P=∫ J(u) on the right, with nominal value ∫(A₀)₁₂ db and error at most the sum over right edges of l(42 E+149·3·10⁻¹¹).

In order of increasing i+j build R of total degree 16. The coefficients on u₁=0 and u₂=0 are exactly the incoming edge polynomials, inherited from neighboring cells internally. Require their endpoint values to agree at u₁=u₂=0. For m,n≥1 with m+n≤16 compute, in ascending total degree,

    R_{mn}=nearest( h l [A₀R]_{m−1,n−1} / (m n) ),

using the same scale and tie rule. To cover the complete product, write A_j,R_k for sums of absolute coefficient entries in each total degree of A₀,R. Count both off-diagonal entries. Use the following integral bound on the mixed derivative residual, even on the cut cells,

    Σ_{m,n≥1, m+n≤16} m n / Q
    + h l [ Σ_{j+k>14} A_j R_k + (42 E+149·7·10⁻¹¹) Σ_k R_k ].

Indeed the unit-square integral is bounded by the summed absolute coefficient errors and the physical mixed derivative scaling cancels the area. Each rounding error per vector is at most 1/Q. Multiply all corner, edge and interior allowances by their local tangent bounds. Add to obtain functional errors ε_X,ε_Y,ε_U.

## From polynomial traces to norms

For each response write r_F(x₀) for the second component of R on the diagonal, a real piecewise polynomial. Its exact coefficients follow by substituting u₁=1−z,u₂=z on each cut cell. The nominal functional has representing vector 4π r_F(x/λ) on |x|≤T, zero elsewhere, since the input norm uses mean square over 8π. Thus for any two nominal responses the inner product of their representatives is

    2πλ ∫_{−D}ᴰ r_F(x₀) r_G(x₀) dx₀.

Use exact polynomial products and integration. The same positive factor 2πλ multiplies the whole matrix, so apply its interval **after** computing the squared norms and orthogonal projection on the unscaled matrix. Use π in (3.14159,3.14160) as in 206, checking via Machin's identity and the alternating arctangent series. Take |λ−1|<3·10⁻¹¹. Compute square roots outward with 64 binary fractional places.

For k,s use 183's intervals. For Z sum the 199 spatial centers with their errors, frequency zero and 16 slabs, including the tail already in the last row. Multiply by −4. Let κ and ν be the midpoints of the intervals k/s and Z/s. Put

    B̂=Ŷ−κ X̂,     Î=Û−ν X̂,      Ĥ=Î+4B̂.

For functional differences use the triangle inequality. For instance the B error is at most

    ε_B= ε_Y+ max|k/s| ε_X + radius(k/s) ‖X̂‖.

Use the analogous ε_I, and take ε_H=ε_I+4ε_B for H=I+4B. These sums can overcount errors. The fixed factor 4 is a change of coordinates in the optimization. It should make the correction bound smaller by reducing the size of H relative to B.

Compute the nominal restricted norm by the squared norm of Ĥ minus its squared inner product with B̂ divided by ‖B̂‖². Require ‖B̂‖>ε_B. In each minimization of ‖H+βB‖ and its nominal counterpart, the absolute value of the minimizing coefficient is at most

    M=(‖Ĥ‖+ε_H)/(‖B̂‖−ε_B)

by Cauchy–Schwarz. Substituting the minimizer from each expression into the other proves that the error of the nominal restricted norm is at most ε_H+M ε_B. For a stress comparison repeat with I in place of H, requiring the nominal norm to agree exactly. Predict a strict improvement using H. Combine the resulting S₀ interval with d,k,s and the new P bound to compute the cost.

### Correction before scoring

The original strict improvement forecast above is already false for the stated allowance. Independent review found that substituting ε_H=ε_I+4ε_B gives the total

    ε_I + ε_B [‖Ĥ‖ + 4‖B̂‖ + ε_I] / (‖B̂‖−ε_B).

Since ‖Î‖≤‖Ĥ‖+4‖B̂‖ this cannot beat the allowance from I with exact norms. Retain that comparison as a failed forecast and check the sign with outward rounding. The original allowances are still valid bounds.

Add a separate control using the shared X response before taking absolute values,

    ε_H* = ε_U + 4 ε_Y + max|Z/s+4k/s| ε_X
            + [radius(Z/s)+4 radius(k/s)] ‖X̂‖.

Use ordinary interval addition of Z/s and 4k/s. This keeps the same nominal Ĥ. Predict the corresponding total bound with ε_H* substituted in both places improves on both earlier totals. Use the smallest of the three valid corrections for the reported S₀ and C₀ enclosures.

## Controls and records

For p=1 and p=cos x compare B,I against the moving 16-slab intervals of 199. Evaluate the trace integrals using λ=1 in the nominal input and prefactor. For cos x use the degree-48 series at x₀, bounding its uniform error by 5⁴⁹/49!. For either input take a common additional allowance

    [3·10⁻¹¹ + 1.5·10⁻¹⁰ + 5⁴⁹/49!] ∫ |r_F| dx₀ /2

using nominal traces for B̂,Î and an upper bound on each absolute integral by the coefficient sums on the pieces. This follows from |cos(λx₀)−cos x₀|≤1.5·10⁻¹⁰, splitting λp(λx₀)−p(x₀) at p(λx₀). Then add ε_B or ε_I, since both inputs have RMS at most one. Require overlap. As a control reverse the sign of the candidate interval and predict disjointness in all four cases.

Record `panels.csv` with cell indices, wave allowances and residual budgets, `traces.csv` with polynomial traces, `bounds.csv` with error totals and norm and cost enclosures, `controls.csv` with comparisons. Preserve misses. A failure of the derivation, any replay discrepancy or a disjoint required comparison withdraws the affected certificate. The control failures alone do not invalidate the proof. Require independent exact replay of the polynomial transformations, joins, rounding tests, tail budgets and final bounds, plus the successful input verifications in 156,183,196,199,217. Regenerate the interior fields in memory. No finite pilot is part of the error estimate.
