# 289 · One early image of the continuous damped wave

Return to the ring of [156](../156-persist/). Use x modulo 8π,
θ=x/4, and

    u_tt+u_t/2 = u_xx+(1−|u|²)u,     u(0,x)=1,    u_t(0,x)=i v(θ).

The unknown v is a **real trigonometric polynomial of degree
at most d**, with sup norm ≤B where B>0 is known. Include the
constant term. Use d≥1. At a single known positive time t
measure |u|² at labelled sites, with a fixed origin. No time
derivative, phase, or Fourier reading is given.

## Predictions

1. For all sufficiently early t, **any 4d+1 distinct sites**
   determine v up to one sign. The time threshold can depend
   just on d,B, even with no minimum spacing. We also give
   stronger thresholds for particular designs, including an
   error bound for equally spaced sites.
2. At any fixed 4d sites, every sufficiently small positive t
   leaves two possible launches distinct even up to sign.
   At 4d equally spaced sites one pair matches for **all** t.
3. The unavoidable sign conjugates the entire solution. Thus
   the positive result determines all future winding magnitudes
   at regular times, including an eventual magnitude if there
   is one. This does not show an eventual winding always exists
   or how to compute it without solving the evolution.
4. At d=2,B=4, eight **specially chosen** fixed sites can leave
   even the eventual magnitude ambiguous. This is sharp for
   a guarantee at **every** choice of distinct sites. We do
   not predict failure for magnitude on every eight-site design.
   Separately two **fixed launches** with different eventual
   magnitudes can match at eight sites depending on t.

The lower bounds concern fixed sites chosen before the data.
They need not apply to an adaptive choice. All conclusions assume
the specified equation and initial field.

## A uniform estimate through second derivatives in the launch

For t>0 define the scaled reading and error

    F_t(v)=exp(t/2)(|u|²−1)/t²,     R_t(v)=F_t(v)−v².

At short times the leading term follows from u_t(0)=iv and
the equation. An error bound for one launch is insufficient to
compare arbitrarily close ones. We will prove, with norms on
the circle,

    ‖R_t(v)−R_t(w)‖ ≤ C t² ‖v−w‖ ‖v+w‖,
    D=d(d+1)(2d+1)/288,    C=39+3D,                                      (1)

provided both launches have norm at most B and

    0<t≤1/4,    2Bt≤1.

We use the same calculation on a complex annulus later. Use
z=exp(iθ) and write a trigonometric polynomial as a Laurent
polynomial. Work on the unit circle or on 1/4≤|z|≤4, using
the sup norm there. In this calculation B means a common norm
bound **on the chosen domain**. For pairs of functions take
the larger norm. Treat u and its conjugate as separate components
U₁,U₂ with velocities iv,−iv and cubic forces U_j−U_j² U_{3−j}.
This gives the original solution on the circle by uniqueness.

Remove the damping by setting Y_j=exp(t/4)(U_j−1). Define
the one-dimensional wave propagator

    L_t f(z)=(1/2)∫_{−t}^t f(z exp(i r/4)) dr.

Then Y has zero initial position and satisfies

    Y(t)=(i,−i) L_t v + ∫₀ᵗ L_{t−s} g(s,Y(s)) ds,
    g_j=Y_j/16 + exp(s/4)(U_j−U_j² U_{3−j}),
    U_j=1+exp(−s/4)Y_j.

This is d'Alembert's formula with forcing, also obtained by
integrating on the two characteristics. Its norms use physical
distance x, so ‖L_t‖≤t. On ‖Y‖≤1 the norm of g_Y is at most
1/16+1+3·2²<14 and the second derivative norm at most 6·2=12.
Also g(s,0)=0. The displayed map acts in the unit ball on
[0,t] with Lipschitz bound 7t²≤7/16 and source norm ≤1/2.
Its iterates converge uniformly. In the annulus case the
solution is holomorphic in the interior by uniform convergence.
On the circle it agrees with the smooth wave. The solution is
smooth in real launch coefficients. Indeed the derivative in Y
of the integral term has norm <1, so the inverse needed for
implicit differentiation exists by a geometric sum. Equivalently
differentiate the iterates and sum the resulting linear integral
series. The trajectory stays strictly inside the unit ball.

For directions h,k of norm ≤1 put V_h=∂_h Y and W=∂_k∂_h Y.
At each s≤t the same estimates on [0,s] give

    ‖Y(s)‖≤2Bs,    ‖V_h(s)‖≤2s,    ‖W(s)‖≤8s⁴.

For the last estimate the forcing contribution from g_YY is
at most 12·4∫₀ˢ(s−r)r² dr=4s⁴ before dividing by 1−7s².
Also

    ‖V_h(t)−(i,−i) L_t h‖≤28∫₀ᵗ(t−s)s ds<5t³,
    ‖L_t h−th‖≤Dt³.

For the second inequality, on each circle of the domain every
Fourier coefficient has magnitude at most one. Hence the second
x derivative has norm at most 2Σ_{j=1}^d j²/16=6D. Integrate
the second-order Taylor bound symmetrically.

The analytic version of F_t is

    [(exp(t/4)+Y₁)(exp(t/4)+Y₂)−exp(t/2)]/t².

Each term with W in its second derivative is bounded by
3·8t² since exp(t/4)+‖Y‖<3. The two products of first
derivatives after division by t² each differ from hk by
≤(5+D)(2+1)t². Thus ‖R_t″‖≤2C t². The switch v↦−v
exchanges components, making R_t even on either domain.
Put a=(v+w)/2 and b=(v−w)/2. On −1≤r,s≤1 all ra+sb lie
in the ball by convexity at the four corners. Integrating
the mixed derivative of R_t(ra+sb) over this square gives
2(R_t(v)−R_t(w)). This proves (1). We will also use
‖R_t′(v)‖≤2Ct²‖v‖ by evenness and integration from zero.

## Two direct sampling estimates

Use (1) on the circle. Put p=v−w, q=v+w, so the difference
of leading terms is pq. Take N=4d+1 sites. Suppose

    max_j |p(θ_j) q(θ_j)| ≥ λ ‖p‖ ‖q‖.

Then at those sites the maximum difference of scaled readings
is at least (λ−Ct²) ‖p‖ ‖q‖. This gives identification up
to sign for Ct²<λ.

**Any fixed sites.** Set s equal to the smallest half-chord
|sin((θ_j−θ_k)/2)| over distinct sites. We can take

    λ=s^{4d}/(2d+1)².

Indeed values of p at any 2d+1 sites determine it by summing
those values times the cardinal functions

    ∏_{k≠j} sin((θ−θ_k)/2) / sin((θ_j−θ_k)/2),

with indices in the selected subset. They have degree at most d
and give one at j and zero at the other sites. Uniqueness
follows by multiplying by z^d and counting polynomial roots.
Each cardinal function has norm at most s^{−2d}. Thus at most
2d sites can have |p| strictly below s^{2d}‖p‖/(2d+1).
Likewise for q. At least one site escapes both exclusions.

**Equally spaced sites.** Take λ=2^{−4d}. To see this factor
z^d p into at most 2d linear factors times its leading coefficient,
assuming p≠0. Replace each factor z−r with |r|<1 by 1−conj(r)z,
leaving its absolute value on the unit circle unchanged. The new
polynomial has constant coefficient with magnitude at least
2^{−2d}‖p‖ because each factor's norm is ≤ twice the magnitude
of its new constant. Do the same for q. Their new product has
degree at most 4d. Its average at these sites equals its constant
by geometric summation. Its modulus there equals |pq|, proving
the bound.

**Accuracy.** If two launches fit intensities to within δ per
site and Ct²<λ, then

    ‖p‖ ‖q‖ ≤ 2δ exp(t/2) / [t²(λ−Ct²)].

Thus the smaller distance to the two possible signs is at
most the square root of the right side. If one launch has
norm ≥a>0 divide the right side by a instead, since the larger
distance is at least a. No global linear inverse estimate holds
near zero. Against the zero launch a small constant velocity
of size ε changes intensities by at most t²(1+Ct²)ε².
An earlier image can reduce the absolute signal despite making
the leading model more accurate.

## One time for every site placement

This is a separate argument removing the dependence on the
minimum separation for **exact** readings only. A degree-d
launch of norm B on the circle has norm at most 4^d B on
the annulus. Indeed apply the maximum modulus principle to
z^d v(z) in the unit disk and to z^d v(1/z) there. Use the
same estimate for p and q.

Predict identification for every distinct N-site placement if

    t≤1/4,    2·4^d B t≤1,    C t² 16^d < 2^{−16d}.                     (2)

Assume p and q are both nonzero. Put

    P(z)=z^{2d}p(z)q(z)=A∏_{j=1}^m(z−r_j),        m≤4d.

There is some radius 2≤R≤4 on which the whole circle satisfies

    |p(z)q(z)| ≥ 2^{−16d} ‖p‖ ‖q‖,

where the norms on the right refer to the **unit** circle.
To prove it, consider the real polynomial

    H(r)=∏_j (r−|r_j|)/(1+|r_j|).

Its magnitude at −1 is one. Put K=4d, and define T_K by
T_K(cos a)=cos(Ka), a degree-K polynomial by the cosine
recurrence. At some r in [2,4] necessarily

    |H(r)|≥1/|T_K(−4)|≥8^{−K}.

Otherwise T_K(r−3)−T_K(−4) H(r)/H(−1) would alternate signs
at K+1 consecutive extrema in that interval including endpoints,
give K intervening roots and also vanish at −1, impossible.
The recurrence gives T_K(4)=[(4+√15)^K+(4−√15)^K]/2≤8^K.

On |z|=R use |z−r_j|≥|R−|r_j||. The quantity
|A|∏(1+|r_j|) bounds ‖p‖ ‖q‖ from above by **separately**
bounding the two polynomial factors z^d p and z^d q. Dividing
by R^{2d}≤4^{2d} now gives the claimed estimate. The reciprocal
circle has the same estimate by real-valuedness of p,q on the
unit circle, which gives p(1/conj z)=conj(p(z)) and likewise q.

On both circles (1) in annulus norm and (2) give a perturbation
strictly smaller than |pq|. If necessary move R slightly inward
from 4, preserving the strict inequality. Thus the winding
of F_t(v)−F_t(w) equals that of pq on each circle, by straight
interpolation. Each is holomorphic between and near both circles.
The outer winding minus the inner counts the intervening zeros
with multiplicity. Indeed factor out those zeros. The remaining
nonvanishing factor has identical windings by radial homotopy,
and each removed linear factor contributes one to the difference.
Consequently F_t(v)−F_t(w) has at most 4d zeros on the unit
circle. This proves the spacing-independent result. The proof
does not supply uniform noise tolerance as sites coalesce.

## Why one fewer reading cannot recover the launch

For **any** 4d fixed distinct sites partition them into two
blocks of 2d. Take p the product of sin((θ−θ_j)/2) over the
first block and q the corresponding product over the second.
These are degree d, each nonzero at every site of the other
block. Scale them to put v=(q+p)/2, w=(q−p)/2 strictly inside
the B ball. For the limiting data v²,w² the difference pq
vanishes at every probe.

The derivative of this difference is q δp on the first block
and p δq on the second. Evaluation at each block is onto by
the cardinal formula, adding one unused node with perturbation
zero. On these two 2d-dimensional perturbation spaces combined
the derivative is invertible. The scaled readings converge in
first derivatives to the limiting map by (1) and its derivative
estimate. Subtract the data difference multiplied by the inverse
limiting derivative as a map on a small closed perturbation ball.
Its derivative can be made smaller than 1/2 and its displacement
at zero tends to zero, so it maps that ball into itself.
Contraction gives equality of all 4d readings for every
sufficiently early t. The perturbed p and q remain nonzero,
hence the launches stay different even modulo sign. For fewer
sites extend the list first. The small-time bound for this
construction may depend on the chosen sites.

At 4d equally spaced positions θ_j=(2j+1)π/(4d) there is a
stronger obstruction. Use v=a cos(dθ) and w=a sin(dθ) with
0<a≤B. Reflection about θ_j sends v to (−1)^j w. The reflected
solution, conjugated if necessary, therefore gives the other
one by uniqueness. Intensities agree at that site for **all**
times. Rotation handles a different grid origin. These launches
have winding zero whenever regular, by their own reflection
symmetries. The same observation applies to every degree-one
launch including a free constant term.

At any number of sites and times v↦−v preserves all intensities
and negates winding. Thus a signed answer still needs information
other than intensities in the unrestricted model.

## Can eight sites also hide the eventual magnitude?

Take d=2, B=4. Use the exact decimals

    v₀=2 sin θ + 1.1723 sin(2θ),         w₀=.05.

The velocity v₀ lies in [253's interval](../253-span/). Hence
its winding stays −1 after time 13. Winding for w₀ is zero,
with no zeros by the initial energy and [156 barrier](../156-persist/).
Changing the sign of v₀ gives a genuine example of the missing
signed answer.

**Fixed launches, sites allowed to move.** For every
0<t≤1/512 we predict at least eight distinct sites where these
two waves have identical intensities. The leading difference
v₀²−w₀² is negative at the four zeros of v₀, namely 0,π and
cos θ=−1/1.1723. On each of the four intervening arcs take
one test point, using cos θ=0 on the large lobes and cos θ=−.95
on the small ones. Then |v₀| is 2 or strictly greater than .07.
The margin in absolute squared difference is at least .0024.
But (1) gives an error at most

    40·11/512² < .0024,

since C<40 and ‖v₀±w₀‖²<11. Thus the signs alternate and give
eight distinct interior equalities. By (2) at t≤2⁻²⁴ these are
all the sites and the zeros are simple. The two launches do
not depend on t. The sites may.

**Fixed sites, launches allowed to move.** Fix instead the
eight sites where v₀²=w₀². The same sign test gives exactly
one in each of the eight subarcs. Each of p₀=v₀−w₀ and
q₀=v₀+w₀ has four simple roots by degree, with no overlap.
For every 0<t≤2⁻⁵⁶ predict a matching pair within 2⁻⁵⁶
of v₀,w₀ respectively and with the same eventual windings.

Here are explicit constants for the perturbation argument.
Add the anchor π/2 to each separate four-site block and use
the larger sup norm of the perturbations δp,δq vanishing there.
On each block any two roots have between them on the shorter
arc a test point or a zero of v₀ with |v₀±w₀|>.02.
Since |v₀′|<5 their angular distance exceeds .008. The anchor
is farther from any root by the same derivative bound. Their
half-chords exceed .008/π>1/512. At each root the other factor
has magnitude .1. Thus the inverse derivative norm from the
eight readings to the two perturbations is at most

    K=50·512⁴ < 2⁴².

In a ball of radius ρ=2⁻⁵⁶ the changes in v,w are each ≤ρ.
The scaled difference at the center has magnitude ≤440t².
Its derivative changes from the limiting center derivative by
at most 2ρ+4·40·4 t², using the product derivative and bound
for R_t′. After multiplication by K the first bound is below
ρ/2 and the second below 1/2. Thus the contraction above works
with these fixed numbers.

### Why these perturbations preserve eventual winding

For w near w₀ the initial energy is ≤4π(.06)²<.939. For v
near v₀ use [156's difference norm](../156-persist/PLAN.md#an-error-norm-that-uses-the-damping)
with m=4, comparing two exact solutions. The reference wave
is bounded by three through time 13 by [253](../253-span/PLAN.md#affine-error-bounds).
Write e for their difference and use mean-square norms in

    Y²=‖e_t+e/4‖²+‖e_x‖²+16‖e‖².

The same one-dimensional estimate gives ‖e‖∞≤3Y. While
Y≤2⁻¹⁴ both waves have magnitude ≤3.1. The shifted derivative
has eigenvalues A−r² and A−3r² with A=17+1/16. Thus

    Y′≤(A/8−1/4)Y<2Y

for positive Y as in 156. Hence Y≤3²⁶ρ<2⁻¹⁴ by continuity.
The difference of square roots of energies is ≤2√(4π)Y since
1+1/256+6.1²/32<4 in the joint norm of 156. The reference
energy at 13 is below .905, so the perturbed one remains below
.939. This holds along the full interpolation of the initial
velocities. Thus the time-13 winding stays −1 by continuity
and persists thereafter.

## Checks and rejection

No numerical pilot. The explicit coefficient and energy inputs
use the verified results of 253. The other thresholds come from
the preceding algebra. Use two independent standard-library
implementations, no staged files. Save `bounds.csv` and
`controls.csv`.

* At d=1 through 12 and B=4 compute D,C and the earliest
  dyadic exponent j≥0 for which time 2⁻ʲ meets each of
  (2) and the equal-spacing test, including the corresponding
  ball conditions. Require the preceding larger dyadic time
  to fail the corresponding sufficient bound. Test the equally
  spaced 4d reflection signs by integer angles.
* Check the numerical inequalities used above by rational
  arithmetic, including the 2⁻²⁴, 1/512 and 2⁻⁵⁶ claims,
  four-lobe signs and gaps, cardinal inverse, terminal
  stability and membership in the 253 interval. Check the
  Chebyshev growth bound at every tested d.

The checks test arithmetic in the analytic argument. No early
image or wave is generated. A failed annulus argument leaves
the direct tests separate. A failed energy estimate withdraws
the dependent winding conclusion. Retain misses.
