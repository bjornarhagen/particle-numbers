# 209 · Why the two directions of a winding excursion differ

[199](../199-imaginary/) allows every finite winding walk from 0 to −1 with an arbitrarily small root mean square change to the imaginary launch velocity. Its pulses can grow in height. What if that height stays bounded?

Use exactly the continuum launch of [156](../156-persist/), allowing an additional smooth **purely imaginary** velocity i b(x) at t=0. Thus

    U_tt + ½ U_t = U_xx + f(U),     f(U)=(1−|U|²)U,
    U(0,x)=1,    U_t(0,x)=i[2 sin(x/4)+sin(x/2)+b(x)],    x modulo 8π.

Assume |b|≤A everywhere and write ε for its RMS on the circle. The following predictions concern **each fixed finite A** and sufficiently small ε. The required smallness may depend on A. W denotes winding only when U is nonzero on the entire ring.

* For every such A, **W≥−2** at every time where defined.
* There is a threshold A†, predicted strictly between 2 and 2.5. For A<A† also **W≤0**. For A>A† there can be **arbitrarily large positive winding**, with the same fixed cap and arbitrarily small RMS. We leave equality open.
* The lower bound −2 is attained for every A≥A★ of [196](../196-cap/), about .406175, again with arbitrarily small RMS. Below A★ only one negative crossing occurs by 196. All these launches eventually have W=−1 permanently.

The negative restriction would disappear for general complex velocity changes by [198](../198-regular/). The sign convention is that a curve passing upward through the negative real axis as x increases crosses it in the clockwise direction.

## Derivatives along the zero curve of the real component

Use u for the unchanged wave. Its only zero is at (t₀,0) by [183](../183-slips/). There set

    v=Re u_t<0,    k=Re u_xx<0,    s=Im u_x>0,
    α=1/4,   d=exp(−αt₀),   P=∫₀ᵗ⁰ J(u(r,t₀−r)) dr,
    J(w)=Re Df(w)[i]=−2 Re(w) Im(w).

We will verify P<0 and r₀=2k/P−s>0. All O estimates below are uniform for the given A and do not depend on derivatives of b. Restrict ε≤2⁻³², so 156 ensures |U|≤7 through time 13 and a permanent −1 afterward. Use the damped wave representation on this time interval,

    Z=exp(αt)(U−u)=i/2 ∫_{x−t}^{x+t} b(y) dy + C,
    C(t,x)=½ ∫₀ᵗ ∫_{x−t+r}^{x+t−r} G(r,y) dy dr,
    G=α² Z + exp(αt)[f(U)−f(u)].

The free integral is O(ε) by Cauchy–Schwarz and periodicity. Since |G|≤149|Z|, the integral inequality gives Z=O(ε), and then C_t,C_x=O(ε) by the endpoint formulas. In particular the real component is C¹-close to the original even when the imaginary derivatives are large.

By compactness and local invertibility at the original zero, all zeros are within O(ε) in time and position of (t₀,0). In a small fixed rectangle the real component stays strictly decreasing in time with opposite signs at the two time faces. Its zero is thus the graph t=T(x). Restrict x to [−Lε,Lε] for a large fixed L, containing all candidate zeros strictly inside and small enough in physical length to stay in the rectangle. Here and below take ε>0, the unchanged case being immediate. Uniformly there,

    T=t₀+O(ε),      T′=O(ε),      q(x)=Im U(T(x),x)=s x+O(ε+x²).

These use Re u_x=Im u_t=0 at the original event by symmetry. We take L large enough that q has strictly negative and positive values respectively at the left and right endpoints. One can choose L before shrinking ε since the unchanged real-zero graph has displacement O(x²) in time, its displacement under perturbation is bounded by a fixed multiple of ε on the original rectangle, and the field error is uniform.

Write b₊=b(x+t), b₋=b(x−t). The exact derivative of the free integral gives Z_x=i(b₊−b₋)/2+O(ε), and Z_t=i(b₊+b₋)/2+O(ε). On the graph this gives

    q′ = s + d(b₊−b₋)/2 + O(ε).

Importantly, these samples use the actual time T(x). We cannot replace it inside b by t₀.

On the full time interval differentiating the source once in space gives

    G_x=(α²+Df(u)) [i(b₊−b₋)/2]+O(ε)

by the uniform bound on Z_x, smoothness of u and Lipschitz continuity of Df on the common disk. Thus C_xx and C_tx are bounded independently of derivatives of b via the endpoint formulas, and so is C_tt=C_xx+G. More precisely,

    C_xx(t,x)=½ ∫₀ᵗ [G_x(r,x+t−r)−G_x(r,x−t+r)] dr.

On the first ray the two b terms become b₊ and b(x+t−2r). On the second they become b(x−t+2r) and b₋. Each traveling term has integral in absolute value O(ε) by substitution. The remaining samples are constant along their respective rays. The real part of their coefficient comes from J. Along the two rays the integrals of J differ from P and −P by O(ε) on the graph, by smoothness of u and its reflection-conjugation symmetry. Hence on that graph

    Re C_xx = P (b₊−b₋)/4 + O(ε).

Differentiate Re U(T(x),x)=0 twice. The terms containing T′ are O(ε) by the bounds on real second derivatives. Since Re U_t=v+O(ε), we obtain

    T″ = −[k + dP(b₊−b₋)/4]/v + O(ε)
       = a + c q′ + O(ε),
    a=−(k−sP/2)/v,      c=−P/(2v),       a/c=r₀.

Thus **a,c are both negative**. The function p=T′−c q has strictly negative derivative for sufficiently small ε even when T itself has many extrema.

## Why two turns backward is a limit

Fix a time t in the rectangle when winding is defined. It suffices to treat regular values of T avoiding the endpoint values. Indeed a zero-free time has an open neighborhood of zero-free times with constant winding by compactness. Critical values of a smooth function of one real variable have measure zero. For example subdivide the compact interval into equal intervals of length h. On those containing a critical point, the range has length O(h²) by Taylor's theorem. Times outside the rectangle have their initial or final winding since they lie outside all possible events.

Take the spacetime rectangle from its earlier time face through t with x∈[−Lε,Lε]. On its boundary the winding of U equals the change in winding from the earlier face, since the complementary spatial interval contains no zero. It also equals the winding there of the map

    (r,x) ↦ (T(x)−r) + i q(x).

Indeed Re U(r,x) is T(x)−r times a positive factor. Its imaginary component equals q(x) plus a continuous multiple of T(x)−r. Interpolate these multipliers to one and zero, respectively, preserving the zero set and hence avoiding all boundary zeros.

Only the last time face can cross the negative real ray, with x increasing on that face. Each component of {x:T(x)<t} in the spatial interval, with endpoints l and h, contributes

    [sign q(l)−sign q(h)]/2.

This uses the continuous argument in the open left half-plane between those endpoints. Equivalently interpolate q linearly there while keeping endpoints fixed, as the real component stays negative in the interior. There are finitely many such components at the chosen regular time. This argument does not require isolated zeros of q.

An interior component has T′(l)≤0 and T′(h)≥0. If its contribution were negative then q(l)<0<q(h). Since c<0 this would imply p(l)<0<p(h), contradicting strict decrease. Only the two boundary components can lower winding. This proves W≥−2 for every fixed cap.

## A second threshold

Put M=dA. Between any two roots l<h of q its derivative lies in [s−M−η,s+M+η] where η→0 with ε. Take M′=M+η≥s by increasing η if needed when M=s. If M<s we may instead use strict monotonicity of q for all sufficiently small ε. For M≥s,

    |∫ₗʰ q(x) dx| ≤ (h−l)² D(M′)/2,    D(y)=(y²−s²)/(2y).

Indeed from both zero endpoints, q is bounded above by the lesser of two straight lines of slopes s+M′ and s−M′. The height of that triangle is (h−l)D(M′). The lower comparison reverses the two slopes.

Since p′=a+O(ε), integration gives

    p(h) < [T(h)−T(l)]/(h−l) < p(l)

whenever D(M)<r₀=|a|/|c| and ε is sufficiently small. For example the right difference from p(l) is at most (h−l)[a+|c|D(M′)+O(ε)]/2. This strict comparison is uniform, even between arbitrarily close roots. It implies strict concavity of the times **restricted to the roots** of q. For three ordered roots the first secant slope is greater than the second by comparison with the same middle p value.

Consequently W≤0. To see this, at a regular time as above consider the roots of q with T>t. If there are none, every component with T≥t contributes zero to the net sign change of q because it contains no root. We then obtain W=−1. Otherwise take the first and last such roots. By the concavity comparison every root between them also has T>t. Between these extremes each component with T<t thus contributes zero. On the left of both extremes the contributions telescope from initial negative q to some sign, summing to 0 or −1. This follows by cutting immediately to the left of the first root, within T>t and before any such root. On the right the signs similarly telescope to the positive endpoint. The argument includes a single extreme root. For M<s the unique root already suffices.

Solving D(dA)=r₀ gives

    A†=(r₀ + √(r₀²+s²))/d.

The upper bound holds below A†. To attain the lower bound take A=A★=s/d and use the odd imaginary three-zero construction of 196, which fits every higher cap as well. These zeros have spatial coordinates −x,0,x by symmetry, with the two outer times equal. The strict comparison forces the center time to be later. The two negative events therefore take the winding to −2 before the positive event takes it to −1.

## Above A†, positive excursions of unbounded height

Fix A>B>A† and reuse M=dB>s for this construction. Choose a ratio R>2 so large that (1−2/R)D(M)>r₀. For any integer n≥0 set z₀=0 and z_j=R^(j−1) for j=1,…,2n+1. We design an odd smooth function g with simple zeros at zero and ±z_j. It equals s z for large |z| and satisfies s−M≤g′≤s+M.

Start piecewise linear on the positive half. From z_{j−1} to z_j use a triangular lobe of sign (−1)ʲ, with the two slopes s−M and s+M in the order needed, starting and ending at zero. Its signed area is (−1)ʲ D(M)(z_j−z_{j−1})²/2. Beyond the final root continue with slope s+M until meeting s z and keep that line thereafter. Extend by oddness. At a root the two slopes from either side agree, including at zero.

For j≥1 the cumulative signed area up to z_j has sign (−1)ʲ and magnitude at least (1−2/R)D(M) z_j²/2. The earlier squared widths sum to at most z_{j−1}², and z_{j−1}≤z_j/R. Thus

    a z_j²/2 + c ∫₀^{z_j} g(z) dz

is strictly positive for odd j and strictly negative for even j. Convolve with a nonnegative even smooth kernel of integral one and sufficiently small compact support. It preserves the slope bounds and the affine pieces around all roots and on the tails. Uniform continuity and strict margins preserve all the displayed signs, with no additional roots. Use this smoothed g.

As in [192](../192-ripples/), put F(z)=(s z−g(z))/d, odd and compactly supported, and launch

    b(x)=−F′((x−t₀)/h)+F′((x+t₀)/h),

periodized with h small. The supports are disjoint, so |b|≤M/d=B<A. The RMS is O(√h). The argument of 192 uses only the smooth compact support and simplicity of the limiting roots. It gives that all zeros lie on |x|≤Ch for some fixed C, with q(hz)/h→g(z) in C¹ on bounded sets. Briefly, the primitive has maximum O(h), spatial integral of its magnitude O(h²), so C in the wave representation is O(h²) with first derivatives O(h). All zeros lie within O(h) of the unperturbed event by local invertibility. The real graph then has T(hz)−t₀=O(h²), T′(hz)=O(h) and the free imaginary field change divided by h tends to −dF(z) with its first derivative. This proves exactly one event near each scaled root and excludes all others. Their signs are opposite to the spatial slopes of g by v<0.

By reflection T′(0)=0 and q(0)=0. Integrating T″−c q′=a+o(1) twice gives

    [T(hz)−T(0)]/h² → a z²/2 + c ∫₀ᶻ g(y) dy

uniformly on bounded sets. At the actual roots z→±z_j the sign is therefore negative for even j and positive for odd j. All 2n positive off-center events occur first, then the positive central event, then all 2n+2 negative events. The winding reaches 2n+1 and later settles at −1. The pulses require the actual t₀ and the time gaps may shrink without bound. This is an existence argument. It prescribes no ordering among pairs on the same side in time.

## Certify the coefficient and try to break the comparison

A short exploratory calculation used the [196 ray records](../196-cap/ray.csv) on the first 77 steps. For each piece we multiplied the recorded real and imaginary centers, then multiplied by −2 and by the piece duration. The sums were about −2.513 and −2.512 using one and eight pieces per step. The approximate per-sum error allowances were .922 and .109 from the component errors, excluding the unsampled tail. This suggested the interval for A† above. Require the exact 156, 183 and 196 verifications. For each of the two subdivisions independently enclose each product −2 Re u Im u using its two rational intervals from 196. Add the following tail bound.

Write t₁=77/16. Along each edge of the backward cone to (t₀,0), integrate the energy flux. The energy density is

    e=(|u_t|²+|u_x|²)/2+(1−|u|²)²/4.

We have e_t=∂x Re(conj(u_t)u_x)−|u_t|²/2. Thus the derivative of the energy inside [r−t₀,t₀−r] at time r is minus the integrated damping loss and two endpoint terms. On the right edge the endpoint term is |u_t−u_x|²/2+(1−|u|²)²/4. On the left replace minus by plus. By reflection the two edge terms are equal and the initial energy on the whole ring is 10π. Therefore ∫₀ᵗ⁰ |u_t−u_x|² dr on the right edge is at most 10π. That edge ends at a zero, giving |u(r,t₀−r)|²≤10π(t₀−r). Use |J(u)|≤|u|² and add ±5(22/7)(4.8707084492−t₁)² to the integral intervals.

Use [196 constants](../196-cap/constants.csv) and [183 nodes](../183-slips/nodes.csv) for the derivative and damping bounds. Compute intervals for P, a,c,r₀ and A†, enclosing square roots on the grid 2⁻⁴⁸. Predict both subdivision levels confirm a,c<0 and r₀>0. Expect only eight pieces to prove 2<A†<2.5. Repeat dropping the two-edge symmetry improvement by doubling the tail allowance. Expect to lose the lower bound of 2. A miss of the numerical bracket is distinct from a failure of either sign.

Save `bounds.csv` with those quantities and `controls.csv` with the following tests.

* Using the eight-piece result and symmetry, compare D(dA) with r₀ for A=1,2,2.5,3. Predict the first two below, last two above. Test (1−2/R)D(dB)>r₀ at B=11/4 and R=4,16,64. Expect success at 64 and failure of the sufficient bound at 4.
* At B=11/4, R=64, n=0,1,3,10 check the triangular areas and the sign of the integrated time at each ideal root using both the cumulative areas and the worst-case bound. Check roots, orientations and peak and final winding. Also set R=2 as a stress of the separation. Preserve inconclusive comparisons. Verify that omitting the conversion P in the curvature would force concavity and fail to explain the positive excursions.
* Use two independent exact implementations. A failed or unresolved comparison withdraws the corresponding numerical conclusion. The general theorem further depends on the analytical reduction, including its fixed-cap assumption, compact exclusion and degree counts. These checks do not simulate a narrow pulse on a grid.
