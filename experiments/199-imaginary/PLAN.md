# 199 · Can purely imaginary velocity prescribe every winding step?

[194](../194-order/) separates the times of the extra zeros in [192](../192-ripples/) with a small real velocity component. Here we predict the same freedom using **only imaginary velocity**. For every finite walk from 0 to −1 in steps of ±1, and every positive root mean square tolerance, there should be a smooth periodic change to the imaginary velocity of [156](../156-persist/) within that tolerance giving precisely those winding changes, all at distinct times. The initial field stays exactly one. Steps need not be separated by a resolvable time on any prescribed grid. There is no uniform bound on the peak size or derivatives of the changes.

The idea is to alter weakly how the two incoming waves convert imaginary motion into real displacement. A second much narrower pair of pulses should then allow us to schedule the zeros individually. The proof depends on a new determinant test on the unperturbed wave. A failure there leaves this construction open.

## A smooth background with asymmetric incoming rays

Use period 8π, α=1/4, f(u)=(1−|u|²)u,

    u_tt + 2αu_t = u_xx + f(u),
    u(0,x)=1,  u_t(0,x)=i [2 sin(x/4)+sin(x/2)].

Denote its unique event by (t₀,0) as in [183](../183-slips/), and write s=Im u_x(t₀,0)>0, k=Re u_xx(t₀,0). Perturb the initial velocity by i(a+b cos x), with two real parameters close to zero. Denote this wave by w and its event coordinates by (T,X). Work in a small signed coordinate around zero.

The event stays unique, with Re w_t<0 and Im w_x>0, by the argument in [189](../189-perturb/) or by C¹ continuity on a compact neighborhood and 156 protection from time 13. The wave depends smoothly on these two parameters through time 13. To see the differentiability needed here, apply the damped wave integral in 192. Uniform radius bounds and the integral inequality give O(|Δa|+|Δb|) field differences. Spatial derivatives satisfy the differentiated integral with Df times the spatial derivative, so the same estimate holds in C¹ in space, using bounded first and second derivatives of f on the common disk. The endpoint formula for the time derivative gives the matching time estimate. Subtracting the linearized wave leaves a forcing quadratic in the increments in C¹ in space, by Taylor expansion of the cubic on a bounded set. Applying the integral estimate again gives a quadratic remainder in the field and first derivatives. These derivatives in parameters are continuous by the same comparison on the linear equations. Higher spatial derivatives on compact time intervals follow by differentiating these equations, or by the same argument in higher spatial norms. Time derivatives then follow from the wave equation. The event coordinates are differentiable by the implicit function theorem.

Define two real measurements using the *moving* event,

    B = Re w_x(T,X),
    I = ∫₀ᵀ [J(w(r,X+T−r)) + J(w(r,X−T+r))] dr,
    J(y) = Re Df(y)[i] = −2 Re y Im y.

At the original launch both B and I vanish by reflection and conjugation. Our target is B=0 with I>0 arbitrarily small. B=0 keeps the real zero graph horizontal at the event. The integrand of I measures first-order conversion of imaginary differences into real forcing along both incoming paths.

For each unit parameter let ξ denote the derivative field at a=b=0. It solves

    ξ_tt + 2αξ_t − ξ_xx = Df(u)ξ,
    ξ(0,x)=0,   ξ_t(0,x)=i   or   i cos x.

Reflection gives ξ(t,−x)=−conj ξ(t,x), so ξ is imaginary on the axis. The two first derivatives of the event coordinates and measurements satisfy

    T′=0,       X′=−Im ξ(t₀,0)/s,
    B′=Re ξ_x(t₀,0) + k X′,
    I′=−4 ∫₀ᵗ⁰ Im { u [ξ + X′ u_x] } (r,t₀−r) dr.

The last formula uses J(y)=−Im(y²). On reflection u is conjugated and both ξ and u_x are negative conjugated, so the two ray contributions agree. If B′_a I′_b−B′_b I′_a is nonzero, the inverse function theorem gives arbitrarily small (a,b) realizing B=0 and I>0.

## Selection and test

A floating-point pilot compared the constant direction with three cosine directions of frequencies 1, 3 and 4 cycles around the ring. On 512, 1024 and 2048 sites starting at x=0 use the centered recurrence of [189's pilot](../189-perturb/PLAN.md), its tangent recurrence with Df and endpoint t=4.8707084491. Use centered differences for spatial derivatives, linear spatial interpolation along the positive incoming ray and the trapezoidal rule over all ticks. On the finest grid the determinant estimates were −.09187, 1.13579 and 2.50234. We selected frequency 4, namely cos x, with estimated determinant 2.49958, 2.50181 and 2.50234 under refinement. No pilot estimate supplies a certificate.

Predict a determinant strictly between 1.5 and 3.5. Require the full 156 and 183 replays. Reuse their exact polynomial W for u. For each ξ build a certified reference Z by the integer tangent construction of [189](../189-perturb/PLAN.md) with the same scale, time rate, degree and modes. Remove the common i from Z. For the constant direction the only nonzero initial entry is at time degree one, mode zero, value 2⁸⁰/16. For cos x the two nonzero initial entries are at time degree one, modes ±4, value 2⁸⁰/32. Conjugation thus includes the extra minus sign in both. Require independent replay of the complete residual through degree 48 and modes ±336.

### Tangent estimates

Through step 78 take E=1.3·10⁻¹³, the 183 position allowance on u−W. Use the 189 tangent norm bound with integral entry

    L_j + 42 E M_j/16,

where L_j is the complete integrated residual estimate on the step and M_j is the sum of absolute coefficients of Z after scaling. This time the tangent is at u itself. Use the same upward rounding to multiples of 2⁻¹²⁸. With Y the resulting final bound on the tangent error norm, use

    ‖ξ−Z‖∞ ≤ 5Y,
    ‖ξ_x−Z_x‖∞ ≤ 4(149·5Y+42 E max_j M_j) + 26 Σ_j L_j.

The second bound follows from integrating the two characteristic equations for the error as in 183. The inhomogeneous terms are the tangent residual and (Df(u)−Df(W))Z. Summing the residual in sup norm costs a factor at most √673<26 by Cauchy–Schwarz per time coefficient. The initial tangent errors are zero.

### Integrate on the incoming ray

Use t₋=4.8707084490, τ₀=2·10⁻¹⁰ so 0<t₀−t₋<τ₀. For each A among W, W_x, Z, Z_x, let M(A) denote its coefficient sum in absolute value after physical scaling. The local polynomial variables are σ=16r−(j−1) and θ=x/4. Apply each physical time derivative by multiplying a coefficient by its degree times 16 and lowering its degree. Apply each physical x derivative by multiplying mode l by i l/4. Use

    D_k(A)=Σ_{m=0}^k binomial(k,m) M(∂_t^(k−m) ∂_x^m A)

to bound kth derivatives along a ray with speed minus one. At (t₀,0) enclose ξ and ξ_x using Z and Z_x at (t₋,0) with the certified errors plus τ₀ times the respective M of the time derivative. Use the full 183 intervals for s and k from `nodes.csv`. This gives bounds for X′ and B′.

For I′ bound the two integrals of Im(u ξ) and Im(u u_x) separately. For a product AB with A=W and B=Z or W_x, evaluate the reference at x=t₋−r on each step through t₋, including the partial step 78. Use 16 equal midpoint slabs per step, with a stress comparison at 1. At a midpoint compute exp(iθ) by its degree-20 series rounding down real and imaginary parts to multiples of 2⁻⁵⁶. Use repeated complex multiplication by the same approximate unit with the same rounding to obtain all positive powers through 128, then conjugation for negative powers.

Require (5/4)²¹/21! + 2⁻⁵⁵ < 2⁻⁵⁴. The error in power j is at most j·2⁻⁵² for j≤128, by multiplying the previous error by 1+2⁻⁵⁴ and adding 2⁻⁵⁴+2⁻⁵⁵. Use the looser bound 2⁻⁴² for every mode. Evaluate the midpoint values with those powers and no other rounding until rounding the final real and imaginary coordinates down to 2⁻⁴⁸.

Let γ_A be the certified sup error E for W, 10⁻¹⁰ for W_x and 5Y for Z. For slab length Δ use

    e_A = γ_A + τ₀ M(A_x) + 2⁻⁴² M(A) + 2⁻⁴⁷,

    error ≤ Δ [ e_A M(B) + e_B M(A) + e_A e_B ]
           + Δ³ [D₂(A)M(B)+2D₁(A)D₁(B)+M(A)D₂(B)]/24.

Indeed the shifted true product incurs the first two terms in each e, and rounding the reference midpoint product incurs the last two. Combining the error allowances includes the two needed quadratic products. The last line is the midpoint remainder for the reference product on that slab from the second derivative bound. Add a final τ₀ (M(A)+γ_A)(M(B)+γ_B) for the unintegrated tail on the last step. Use interval operations on X′ and the resulting integrals, including the sign and factor −4 in I′. Compare also a control omitting both X′ contributions as though the event location were fixed. That control measures a different derivative and cannot establish independence of B,I.

## Distinct times from only imaginary pulses

Assume the determinant test passes. Choose a smooth background w as above with B=0, I>0. Allocate at most half the desired RMS tolerance to this change. Keep total RMS at most 2⁻³² for 156 protection. Fix this background before narrowing the pulses. Put

    v = Re w_t(T,X)<0,    S=Im w_x(T,X)>0,     d=exp(−αT).

Use signed coordinates about X. For the requested walk take the odd F of 192, substituting S,d for the original slope and damping. Thus S z−d F(z)=S ψ(z) has simple roots at j=−N,…,N, where N is the number of upward steps. Match the signed roots to ranks r_j in the walk as in 194. Let L(z) be the compact smooth interpolation of those ranks in 194, and put H=L′. For p=3/4 add to the launch velocity the derivative of the purely imaginary periodic primitive

    P_h(x) = i hᵖ [H((x−X−T)/h)+H((x−X+T)/h)]
              −i h [F((x−X−T)/h)−F((x−X+T)/h)].

Its RMS velocity is O(h^(p−1/2))→0. Its peak velocity may grow like h^(p−1). The two incoming locations are distinct on the ring, and remain so for all sufficiently small background changes. Denote the new field by U.

### Where can its zeros hide?

Through time 13 put

    Z₀(t,x)=[P_h(x+t)−P_h(x−t)]/2,
    Z₁=exp(αt)(U−w)=Z₀+C.

The argument of 192 gives C=O(h^(1+p)) and C_t,C_x=O(hᵖ), using ‖P_h‖∞=O(hᵖ) and its integral norm O(h^(1+p)). All waves stay within radius seven by 156. The real change comes entirely from C.

Outside a small fixed neighborhood of (T,X), no zeros are possible by compactness through time 13 and the later protection. In that neighborhood the background is locally invertible, so |w(t,x)| bounds |x−X|+|t−T| from below by a positive multiple. Thus all candidate zeros have both offsets O(hᵖ). The real component vanishes on a single smooth graph t=T_h(x), since Re w_t<0 persists locally, the end signs persist and the real derivative change is O(hᵖ). By B=0 and Taylor expansion,

    |T_h(x)−T| = O((x−X)²+h^(1+p)).

In particular on all candidate zeros τ=(T_h(x)−T)/h=O(h^(2p−1)) tends to zero. If |x−X|/h exceeds the support radius of H,F by at least one, the free term Z₀ therefore vanishes at such points. The lower bound from invertibility then forces |x−X|=O(h^(1+p)), a contradiction there. Every zero lies in |x−X|≤Mh for a fixed M, enlarged to contain the supports and all target roots.

For x=X+hz, |z|≤M we have τ=O(hᵖ) and

    ∂z τ = T_h′(X+hz) = O(hᵖ).

Indeed Re w_x=O(h) along this graph by B=0 and smoothness. The real perturbation has derivative O(hᵖ). In Im U(T_h(X+hz),X+hz)/h, the background tends to S z with derivative S. The correction from C and its derivative tend to zero. The imaginary free term before damping, divided by h, is

    h^(p−1) [H(z+τ)−H(z−τ)]/2 − [F(z+τ)+F(z−τ)]/2.

The first term and its derivative are O(h^(2p−1)) by smoothness. Hence the scaled imaginary graph values converge in C¹ to S z−d F(z). The 192 simple-root and compact-exclusion argument gives exactly one zero at each scaled position z_j(h)→j and no others, with the prescribed signs. Here and below z_j(h) denotes the actual scaled root near j.

### Why the times separate

The real correction from the larger primitive now determines the change of event time across this scaled window. In the wave integral for C use the source

    G=α² Z₁ + exp(αt)[f(U)−f(w)].

Then uniformly G=(α²+D f(w))Z₀+O(h^(1+p)+h^(2p)). At the graph point t=T_h(X+hz), x=X+hz,

    C_x(t,x)=½ ∫₀ᵗ [G(r,x+t−r)−G(r,x−t+r)] dr.

For fixed 0<r<T along the positive incoming ray, Z₀(r,x+t−r)/hᵖ tends to i H(z)/2, since P_h(x+t) has that leading value before division by two and P_h(x+t−2r) misses both supports. The negative incoming ray analog tends to −i H(z)/2. No other image enters because 2T<8π and T stays close to t₀. Both approximations hold uniformly on |z|≤M and r away from the endpoints. Since G/hᵖ is uniformly bounded, cutting off arbitrarily short endpoint intervals gives uniform convergence of the integrals. Taking real parts yields

    Re C_x(t,x)/hᵖ → I H(z)/4.

The α² term is imaginary at leading order. In implicit differentiation Re w_x=O(h)=o(hᵖ) and Re U_t→v. Consequently

    T_h′(X+hz)/hᵖ → −d I H(z)/(4v)

uniformly. Integrate in z to obtain

    [T_h(X+h z_j(h))−T_h(X)]/h^(1+p) → −d I [r_j−L(0)]/(4v).

The multiplier of each rank is strictly positive. Thus all times are distinct and in the requested order for small h. The signed count at each isolated zero gives its one-step winding change. Only the existence of an appropriate h is claimed. Its size may depend on the walk, the required RMS tolerance and the chosen background.

## Records and rejection

Keep `tangent.csv` with the two complete polynomial references and residual bounds, `slopes.csv` with endpoint derivative and measurement intervals, `quadrature.csv` with one row per step, direction and slab rule for the two integrals, and `controls.csv` with the determinant tests. Record failure of the numerical forecast separately from failure to exclude zero. Require exact rational computations and an independent checker including full residual replay and all quadrature sums. A fast audit may use the saved residual bounds. No pilot or quadrature on a perturbed *nonlinear* launch is used. The determinant test supports the smooth-background construction. The arbitrary ordering result also depends on the limiting argument and the interpolation proof of 194.
