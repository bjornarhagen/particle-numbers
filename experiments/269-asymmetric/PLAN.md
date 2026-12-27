# 269 · Can even the corrected fold give a wrong count?

Take the **exact decimal** second sine amplitude of the finer
power-13 run in [244](../244-cusp/folds.csv). Try to prove the
number and order of *all* zeros for a whole interval of cosine
amplitudes. Use x modulo 8π, θ=x/4 and

    u_tt+u_t/2 = u_xx + f(u),        f(u)=(1−|u|²)u,
    u(0,x)=1,    u_t(0,x)=i[2 sin θ+b sin(2θ)+c cos θ],
    b=1.1724212688859552,             |c|≤a=.0000325.

Let b★ be the critical amplitude at c=0 from [246](../246-critical/).
Use the exact scale C and correction κ of [257](../257-correction/).
Write

    μ=b−b★,       ρ=|c|/(C μ³ᐟ²),       k=(1−ρ)/μ.

The leading rule puts the fold at k=0. The first correction puts it
at k=−κ, about 28.834. The latter rule is asymptotic. A discrepancy
at finite μ would measure the effect of higher terms.

## Forecasts

Predict a unique fold magnitude c★ in (0,a). Give counts on the
entire ring, including all later times.

| Cosine magnitude | Spacetime zeros | Winding across successive event times |
|---|---:|---|
| Zero | 3 | 0 → −2 → −1 |
| Strictly between 0 and c★ | 3 | 0 → −1 → −2 → −1 |
| Exactly c★ | 2 | 0 → −1 → −1 with a double zero last |
| Above c★ through a | 1 | 0 → −1 |

Predict c★ strictly inside **each** of these intervals, with
separate scores. The endpoints are amplitudes multiplied by 10⁶.

| Purpose | Lower | Upper |
|---|---:|---:|
| Old 244 flanking launches | 32.3289776174654 | 32.37468751146187 |
| Finite test of the 257 counts | 32.3465 | 32.354 |
| Challenge the first correction | 32.3510 | 32.3527 |
| Tighter test of the calibration | 32.3518 | 32.3522 |

Also test the 244 launch at 32.46610729945481 in these units for
a single event. Check all threshold comparisons independently using
the closed enclosures of b★, C, κ and outward square roots at
2⁻⁸⁰ spacing. Predict the following.

* The flanking launches both have ρ<1. The leading rule gives three
  at both. The upper launch has only one event.
* The entire range 1−28μ≤ρ<1 is covered with one event. At ρ=1−30μ
  there are three.
* At 32.3510 the first correction already predicts one event,
  yet there are three.
* At the actual fold 28.47<k<28.59. Even if this last test fails,
  check 28.35<k<28.79 from the preceding bracket.

Use all successful bounds. Keep any missed forecasts.

## Selection and exploratory estimates

The exact c=0 result in [253](../253-span/) and the numerical fold
and peak in 244 guided the domain, signs and probe positions.
The finer 244 calculation used its own critical b and scale, with
nominal excess 2⁻¹³. Interpolating its peak heights gave k about
28.53 in those coordinates. Taking the very same interpolated
cosine, about .000032353024, and using the newer critical b and
scale gives about 28.27. The critical b difference of about
2.6·10⁻⁹ matters here. If a shift in the location of the numerical
transition accounts for most of the difference, the value 28.53
should transfer better. The tight test targets this explanation.
The [257 bounds](../257-correction/bounds.csv) were available from
its driver. Require full replay of 246 and 257 for comparisons to
the proposed scales. The physical count tests here are independent
of those scales and of the earlier numerical counts.

We estimated costs with archived absolute sums, **without computing
any new wave**. At |c|=3.26·10⁻⁵ we substituted the wave, cosine,
second sine and mixed responses in 257 as proxies for the four
fields below. The estimated early error near step 71 from omitted
terms of order three was about 10⁻¹⁰, versus about 6·10⁻¹⁵ from
order four. With 253 sine responses as a proxy in the late growth
estimate, omitting quadratic terms from step one suggested a
terminal error around .00037. Dropping to linear order only after
step 71 suggested about .000016 from the quadratic source, or
about .000004 after step 96. These exploratory substitutions give
no bound on the actual errors. Choose the switch at step 71.
The probes around the peak use the 244 scaled position near
−.574828 and the 257 scale to give tan(x/8) about −.0048093.

## Use cubic dependence on the cosine through the event

Use the polynomial scheme of [246](../246-critical/PLAN.md)
and [257](../257-correction/PLAN.md). Use h=1/16, σ=16t−j+1 on
step j, time degree 16 and S=2⁸⁰. All stored Fourier coefficients
in exp(iℓθ) are real integers in units of 1/S. Set

    b₀=5035511007/2³²,       η=|b−b₀|<1.46·10⁻¹⁷,
    F=w+i c p+c²d+i c³e.

Use modes ±128 for w and ±80 for p,d,e. Start w with b₀,c=0
and p with zero position and velocity cos θ. Start d,e with zero
data. On steps 1 through 71 use all four fields. On steps 72
through 208 keep only w,p and bound the effect of the dropped terms
at the join. Let n be the highest power retained, three or one.

Cancel each coefficient through c degree n in the wave residual
by nearest rounding with ties up. Transfer the exact field and σ
derivative at every join for the retained coefficients. The nonlinear
term in the residual is F² conj(F). With a bar for pointwise
conjugation, its four coefficients after removing i for odd powers
are

    w² w̄,
    2|w|²p−w²p̄,
    2|w|²d+w²d̄ + 2wp p̄−p²w̄,
    2|w|²e−w²ē + 2p(dw̄+wd̄)−2wd p̄+p²p̄.

The bars reverse the Fourier rows. The sign from conjugating i
is essential. These scalar integer calculations require real Fourier
coefficients **after** the indicated phases are removed. This follows
from the initial rows and the displayed operations. The physical
fields may have both real and imaginary parts. Apply the estimates
below to their complex magnitudes.

Use complete residuals through σ degree 48 and modes ±384 for w,
±336 for the other three. Keep the [246 integrated RMS bounds](../246-critical/PLAN.md#enclose-the-continuous-wave-and-two-tangents)
I_j for c coefficient j, including all polynomial tails. Here j
as a subscript on I refers to a power. Check the packing range
for every product. For the three smaller fields ten times the
largest single triple bound (17·257)² times the cube of the input
coefficient cap suffices, by the sums of absolute multipliers above.

## Error and cosine response

For each retained field take the absolute coefficient sums of
[248](../248-global/PLAN.md) after physical differentiation.
Use W_m,P_m,D_m,E_m for spatial derivatives of order m. Use
two subscripts for time and space orders in that order. Form

    L(z,y)=Σ (W_m+z P_m+z²D_m+z³E_m)yᵐ/m!,      0≤m≤2,
    J(z)=Σ I_j zʲ,                              0≤j≤n,
    N_m(z)=m! [yᵐ] (terms of z degree >n in L³).

Omit dropped fields. Evaluate at z=a unless indicated. Set
X_m=m! [yᵐ] L and X_c=∂_z L(a,0). Products and conjugation preserve
the magnitude bounds and the y powers implement the product rule.
All terms of degree above n in the residual come from the cubic.
Thus the integrated RMS residual of F is at most J+hN₀, and that
of its derivative in c is at most J′+hN₀′ with primes here taken
in z. Deleting low powers **before** differentiating retains the
order n+1 contribution. The integrated supremum of spatial derivative
m of the residual is at most 28·96ᵐ J+hN_m by 246.

Use the shifted norm and step multiplier g of [156](../156-persist/PLAN.md)
based on w, with U≤6 and λ<128 as in 246. Start Y at η and on
each step use

    Y ← g(Y+J+hN₀),      ε=5Y,
    Y<1/4096,            384(X₀−W₀+ε)<1.

The inequalities keep the radius below three and its square within
1/64 of |w|² all the way between F and u. Indeed the distance is
less than 1/384 and the sum of radii less than six. This closes
the growth estimate by continuity.

Through step 71 also bound Y_c, the shifted norm of u_c−F_c.
Start at zero. As in 246 the linear equation uses Df(u), with
additional source bounded by 18ε X_c from the change in Df
between F and u. Start (d₁,d₂,d₃) at (η,η/2,η/4) for the initial
characteristic differences. Use the [253 recursions](../253-span/PLAN.md#affine-error-bounds)
in this order with fresh values.

    Y_c ← g(Y_c+J′+h(N₀′+18ε X_c)),
    d₁ += h(27ε+N₀)+28J,
    d₂ += h(27d₁+18ε X₁+N₁)+28·96J,
    d₃ += h(27d₂+18ε X₂+18d₁(2X₁+d₁)+6ε X₁²+N₂)+28·96²J.

The spatial errors through order three are bounded by d₀=ε,
d₁,d₂,d₃. After a time derivative use d_{m+1}+d_m/4 at spatial
order m≤2. For u_c the pointwise error is at most 5Y_c.

After the tests on step 71 add a²‖d‖_Y+a³‖e‖_Y to Y for step 72,
using the joined position and velocity. Throughout, ‖v‖_Y² is the
mean of |v_t+v/4|²+|v_x|²+9|v|²/4. Use Parseval and round roots
up to multiples of 2⁻⁸⁰. Round all energy and characteristic
updates up to multiples of 2⁻¹²⁸.

At time 13 require Z=Y+a‖p‖_Y<.01 and (88/7)(√J_w+3Z)²<.939,
using the 156 terminal energy J_w and its root rounded as above.
Then [253](../253-span/PLAN.md#all-times-and-all-positions)
excludes all later zeros.

## Exclude the rest of spacetime and test the graph

Use the exact [248 charts and rectangles](../248-global/PLAN.md#cover-every-earlier-time-and-position)
through step 208, its physical bisection rule and its limit of 22
per coordinate. In every ordinary exclusion rectangle apply the
same componentwise second-order Taylor bound on w. Add ε and

    a (absolute center component of ip + P₁₀ h_t + P₀₁ h_x)
       +a²D₀+a³E₀,

omitting dropped fields. Require a strict exclusion in at least
one component. The use of **ip** rotates the components of p.
Both signs of c are covered. Reflection
u(t,−x,b,−c)=conj u(t,x,b,c) supplies the other half of the ring.

On the remaining patch

    4.375≤t≤4.40625,       |y|≤1/64,        y=tan(x/8),

write u=R+iI. Test R_t<−.30 and R_xx<−.30. On the early time face
test R>0 at both spatial endpoints. On the late time face test
R+R_x²/.60<0 at x=0. Strict concavity and the upper tangent
parabola imply the desired opposite signs on the entire time faces.
Hence R=0 defines a unique graph t=τ(x,c) throughout the patch.
Put q(x,c)=I(τ(x,c),x,c).

Use the PDE and real differentiation to evaluate the graph
derivatives. For each field component A put

    u_tt=u_xx−u_t/2+f(u),
    u_xtt=u_xxx−u_xt/2+Df(u)u_x,
    u_ttt=u_xxt−u_tt/2+Df(u)u_t,
    Df(u)v=(1−|u|²)v−2u Re(conj(u)v).

Take primes now in physical x, so

    τ′=−R_x/R_t,      q′=I_x+I_t τ′,     q_c=I_c−I_t R_c/R_t,
    B(A)=A_xx+2A_xt τ′+A_tt τ′²,
    τ″=−B(R)/R_t,     q″=B(I)+I_t τ″,
    V(A)=A_xxx+3A_xxt τ′+3A_xtt τ′²+A_ttt τ′³+3(A_xt+A_tt τ′)τ″,
    τ‴=−V(R)/R_t,     q‴=V(I)+I_t τ‴.

On all patch rectangles test q‴>0 and q_c<0 by the formulas,
even away from the graph. At y≥.00375 also test

    R_x<0,          R_x I_c−R_c I_x>0.

Include both tests on rectangles reaching that threshold.
Reflection gives the reversed signs at y≤−.00375. The signs for
R_t,R_xx,q‴,q_c are invariant under reflection.

For each needed derivative of order (j,m) of u, enclose each
component of the w center with radius

    W_{j+1,m} h_t+W_{j,m+1} h_x +a P_{j,m}+a² D_{j,m}+a³ E_{j,m}
       + the corresponding derivative error.

For u_c use ip at the center with radius

    P₁₀ h_t+P₀₁ h_x +2aD₀+3a²E₀+5Y_c.

Use interval arithmetic in the graph formulas. A rectangle passing
all its tests needs no children. Stop patch subdivision at depth 16
in each coordinate measured from the original full square. Stop
either type of search within each initial rectangle at 100000 visits
if needed. Record unresolved coverage and withdraw the dependent
proof if either limit prevents completion.

## Direct probes on the graph

Use c≥0. At the rational positions below require the stated signs.
For all-c tests use 16 equal subintervals of [0,a]. Use the full
symmetric range for the time face tests by direct interval evaluation.

| y | Parameter | Test |
|---:|---|---|
| −.00625 | all | q′>0 |
| −.00375 | all | q′<0, q″<−.001 and τ earlier than at zero |
| 0 | all | q′<0 |
| .0075 | all | q′>0 |
| .0075 | 0 | q<0 |
| .01125 | a | q>0 |

At each y and parameter interval use 48 bisections on the time
range of the patch with Re F evaluated at the parameter midpoint.
If Re F>0 move the lower endpoint, otherwise the upper. This just
selects a rational trial time t₀ at the final midpoint. Bound R
there with the complete c interval and error ε. Require
r=sup|R|/.30 smaller than both distances to the time edges.
Then |τ−t₀|≤r. Evaluate F and its needed derivatives with interval
powers of c at the trial time, adding the corresponding errors and
the absolute coefficient bounds for one further time derivative
times r. Use outward rounding to 2⁻⁸⁰ for field intervals before
substitution in the formulas.

For every bracket endpoint and the additional 244 test at 32.46610729945481
use this method with the **single** parameter and y=−.0048093.
At the lower endpoints test q>0. At upper endpoints and at the
additional launch test

    q + q′²/.002 < 0.

Indeed q‴>0 implies q″<−.001 throughout the interval between
−.00625 and −.00375 by the right-edge probe. The tangent parabola
in physical distance gives this upper bound on its maximum.

## From these tests to the full counts

The signs and q‴>0 give exactly two zeros of q′ by strict convexity.
The negative one is a local maximum between the two negative probes.
The positive one is a local minimum before y=.0075. By q_c<0 and
reflection, q is negative at −.01125 and .0075 and positive at
.01125 for every c≥0 tested. Also q(0,c)≤0 with equality only at
zero cosine. Thus there is one root between .0075 and .01125 on
the increasing side, and any other roots lie between −.01125
and zero, including zero at c=0.

The maximum decreases strictly with c since its position is smooth
and q_c<0. The bracket tests force exactly one fold, with q″<0 and
q_c<0 there. Below it the other two roots straddle the maximum.
Above it both are gone. With the convention of [246](../246-critical/)
the signed determinant in (t,x) is

    R_t I_x−R_x I_t=R_t q′.

The two outer simple roots have negative sign. The middle root
has positive sign. The double zero has local degree zero by a small
increase in c, removing the pair in an isolating neighborhood.

At each outer root for 0≤c<c★ the derivative of the event time is

    (R_x I_c−R_c I_x)/(R_t q′).

The positive outer root moves earlier and the negative one later.
They start together at c=0 by symmetry, so the positive root is
first for c>0, including at the fold by continuity. The middle root
is later than the negative outer root. Indeed τ increases strictly
with x up to y=−.00375 on that side. At the time of the leftmost
root R is still positive at −.00375 and at zero by the time probes.
It stays positive in between by concavity. This covers the middle
root even when it enters that interval. Reflection preserves signs
and times for negative c. Starting from winding zero, each local
degree gives the jump across its event time.

## Records and rejection

Save all residual and error summaries in `steps.csv`, coverage and
margin summaries in `boxes.csv`, and the graph probes, threshold
comparisons, join norms and terminal checks in `bounds.csv`.
Use integers and rational arithmetic. A full independent replay
must verify every initial row, join, mode, time degree, complete
bivariate residual, error bound, chart decision and graph test.
A fast check may accept the polynomial, coverage and probe
summaries. The earlier 244 decimals are fixed targets. No old
event count enters the proof.

A single failed sign or exclusion withdraws the corresponding
inference. A wrong coefficient, phase factor, derivative or error
bound withdraws every dependent result. Keep comparisons to 244,
to the leading rule and to its correction separate. This is a
single finite b test. It gives no uniform bound on the accuracy
of the correction as b varies.
