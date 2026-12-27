# 183 · Where did the first turn come from?

[156](../156-persist/) certifies winding −1 by time 10 and permanent protection by time 13 from

    u_tt + ½ u_t = u_xx + f(u),    f(u)=(1−|u|²)u,
    u(0,x)=1,    u_t(0,x)=i v(x),  v=2 sin(x/4)+sin(x/2).

Here x is periodic with period 8π. The initial winding is zero. The end result leaves open whether several zeros made and then undid other turns.

**Forecast, chosen from a pilot.** The only zero in the whole evolution is at x=0 and 4.8707084490<t<4.8707084492. It is transverse with negative sign in the (time,space) orientation. Try to prove this with no assumption on the winding between the two endpoints.

The exploratory calculation used the successful 156 time polynomials at half and full steps on 2048 equally spaced points. It saw one sampled change at step 78, closest to x=0. A floating-point root of the axial polynomial there suggested t=4.8707084490933115. At that approximate time the reference had Re w_t≈−.377314, Im w_x≈.120194, Re w_xx≈−.543857 at zero and Re w≈.93233 at the opposite axis. We inspected coefficient sums over steps 75 through 81 to size the axial neighborhood. These numbers suggest the boxes and targets. The proof must use separate exact comparisons and cover every other point.

## Why a zero can sit exactly on this axis

The initial data satisfy u(0,−x)=conj(u(0,x)) and the same symmetry for the velocity. Uniqueness preserves it. In particular u is real at x=0 and x=4π. An isolated off-axis zero would have a partner at −x. Reflection in space and conjugation both reverse orientation, so corresponding transverse zeros have the same sign.

Both axes start with zero velocity. Their neighboring data differ sharply. The Taylor expansions at the axes are predicted to be

    Re u(t,0)  = 1−t⁶/180 + O(t⁷),
    Re u(t,4π) = 1−t¹⁰/3686400 + O(t¹¹).

Here is a local explanation. Write u=1+a+ib and y for distance along the ring from the chosen axis, with sign. If v starts with B y^p, the leading homogeneous polynomial in b(t,y) is the free wave

    b₀(t,y) = B[(y+t)^(p+1)−(y−t)^(p+1)]/[2(p+1)].

It has total degree p+1. The leading real forcing is −b₀², so a first occurs at degree 2p+4. These statements follow by matching degrees in the equations. Each use of the wave operator with zero initial data raises the source degree by two on inversion. A damping term has only one derivative. The real force has no term linear in b and is −2a−3a²−a³−b²−ab². The imaginary force is −2ab−a²b−b³. Smooth initial data permit this finite Taylor argument, with smoothness also following by differentiating the local wave integral on bounded times.

At zero, p=1 and B=1. At 4π, p=3 and B=−1/64. This gives b₀=yt and −(y³t+yt³)/64 respectively. The leading real term at y=0 is

    −½ ∫₀ᵗ ∫_{−(t−s)}^{t−s} b₀(s,y)² dy ds.

The first coefficient is −1/180. The second is −(2·2!6!+2·4!4!)/(64²·10!)=−1/3686400. Check the coefficients independently from the complete equation through order ten. The expansion distinguishes the initial responses. It cannot be extrapolated to a zero at time 4.87.

## Bounding the derivatives of the true wave

Use only the exact-velocity case and the second trajectory of [156](../156-persist/PLAN.md). Its reference w is piecewise polynomial with step variable s=16t−(i−1), Fourier basis exp(i l θ), θ=x/4, scale S=2⁸⁰, |l|≤128 and time degree 16. Write R=w_tt+½w_t−w_xx−f(w).

We require all 208 full steps and the permanent endpoint of 156 independently verified. This study reuses its certified bounds and exact polynomials. It does not replace the full 156 residual replay. Set B=26·10⁻¹⁵. Check each saved energy error Y is below B and the sum of the 208 integrated residual bounds I is below B. The 156 argument controls Y at every intermediate time as well. For e=u−w it gives

    sup |e| ≤ 5B,    |w|≤6,    |u|<7.

All supremum bounds here are uniform in space. The Parseval estimates defining I use each coefficient of the time polynomial separately, and at most 769 spatial frequencies occur. Cauchy–Schwarz on each coefficient gives

    ∫ sup |R| dt ≤ 28B,       ∫ sup |R_x| dt ≤ 96·28B,

over the whole run. The second bound uses |l|≤384. Similarly sup |w_x|≤32√257·6<4000 from |w|≤6.

Put α=1/4. Use both signs and integrate along characteristics,

    (∂t∓∂x+α)(e_t±e_x+αe)=α²e+f(u)−f(w)−R.

The initial errors vanish. The combinations on the left stay continuous across step boundaries, as do their spatial derivatives. The time integral of the exponential kernel is at most four. On the radius seven disk, ‖Df‖≤148 and ‖Df(u)−Df(w)‖≤42|e|. Thus the two combinations each have magnitude at most

    D = 4·149·5B+28B.

Half their difference bounds |e_x|. Their average bounds |e_t+αe|. Both |e_x| and |e_t| are below 10⁻¹⁰. Differentiate the same identities once in x. The differentiated combinations are bounded by

    4(149·10⁻¹⁰ + 42·4000·5B) + 96·28B < 2·10⁻⁷.

Hence |e_xx|<2·10⁻⁷. No differentiated error is inferred from small field values alone.

## One transverse zero in a narrow strip

Let M_ab be the per-step sum of |a_{j,l}| times the falling factorial j(j−1)…(j−a+1) and |l|^b, divided by S. Then |∂s^a ∂θ^b w|≤M_ab. Use the axial strip θ∈[0,2 atan(1/256)] on step 78 only, including its reflection. It lies inside |θ|≤1/128.

* At θ=0 require Re u_t<0 on the whole step. Bound Re w_s by its value at s=0 plus M₂₀ and restore the time factor 16.
* Require Im u_θ>0 throughout the strip. Subtract M₁₁+M₀₂/128 from Im w_θ at s=θ=0 and allow for 4·10⁻¹⁰ error. Thus no off-axis zero is possible there.
* Check real signs at 4.8707084490 and 4.8707084492 with the 5B allowance. Then the axial zero exists and is unique. Check its time derivative and spatial derivative on the full closed time bracket using endpoint values plus first derivative remainder bounds. At the zero symmetry makes u_t real and u_x imaginary. The signed Jacobian det(u_t,u_x) equals Re u_t Im u_x, predicted strictly negative. A simple zero with that orientation lowers winding by one by taking the change of argument along the boundary of the time-space strip, with increasing space pointing along the final face.
* On that same bracket check −.378<Re u_t<−.377, .120<Im u_x<.121 and −.544<Re u_xx<−.543 on the axis. At the zero f(0)=0. Predict negative acceleration because the negative curvature contribution exceeds the opposing damping contribution. Also require Re u>.93 at the opposite axis throughout that bracket. This test diagnoses forces at the zero without attributing the entire earlier motion to a single term.

## Excluding every other zero

By symmetry only 0≤θ≤π needs testing. Use two charts, each with 0≤y≤1,

    θ=2 atan y            or         θ=π−2 atan y,
    exp(iθ)=[±(1−y²)+2iy]/(1+y²).

On each step start with [0,1]² in (s,y) for each chart. For step 78, first chart only, replace the y range by the eight intervals [2⁻ⁱ,2¹⁻ⁱ] for i=1,…,8. The omitted strip was handled above. The chart may have a negative derivative but |dθ/dy|≤2.

At each rectangle center (s,y) evaluate both components of w exactly by rational arithmetic. If the larger absolute component exceeds

    5B + M₁₀ Δs/2 + M₀₁ Δy,

where Δ denotes full width, the entire closed box excludes zero. Otherwise bisect the direction of the larger contribution, using s on a tie. Allow at most 20 splits along each coordinate after the initial partition. Use the other axis if the chosen one has reached its limit. Count an unresolved rectangle as failure of the global exclusion. There is no extension of the search in the scored test.

Once t=13 is reached, [156's energy bound](../156-persist/README.md#planned-result) excludes every later zero. Earlier exclusions here are independent of the final harmonic count. The local orientation, global count and force comparison are distinct claims and can fail separately.

## Checks

Use exact integers and fractions. Save error and regularity estimates in `bounds.csv`, box counts and margins per chart and step in `boxes.csv`, bracket, derivative and acceleration comparisons in `nodes.csv`, and the leading jets in `mechanism.csv`. As controls the real effect at the second axis should have lower-degree terms all zero, reflecting the launch should exchange the axes and reverse the winding change, and the leading coefficient should vanish at both axes if the cubic force is removed. The last case keeps a linear real background independent of v. For that control compare the extra displacement against the run with v=0.

Recompute signs, bounds and the full partition independently. A fast check may rely on the stored exclusion summaries. The full replay must evaluate every tested center in a different form, including the rational angular coordinates and the reflected chart, and account for every closed subrectangle. Both checks require the successful [156 trajectory replay](../156-persist/README.md#reading-the-tables) for the residual and energy inputs. No estimate for generic perturbations or the first slip of another launch is claimed.
