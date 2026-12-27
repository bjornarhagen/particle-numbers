# 330 · What is the least launch energy for a different reading?

The [timing map](../326-uniform/) allows pulses with
unbounded energy. If we can pay for just one change, which
way will it go? Can many loops ever cost as little as one?

## Predictions

Use the continuous ring of length L=8π, α=1/4, and

    u_tt+u_t/2 = u_xx + (1−|u|²)u,
    u(0)=1,    u_t(0,x)=i[2 sin(x/4)+sin(x/2)+P_x(x)].

Write U for the launch with P=0. Take smooth real periodic
P with (mean |P|³)^(1/3) ≤ δ and 0<δ≤2⁻⁴². Keep every velocity
coefficient through any fixed finite index d≥2 unchanged.
Measure **extra initial energy** in the units of
[293](../293-forecast/). By orthogonality the full initial
energy is 10π+B where

    B = (1/2) ∫ |P_x|² dx.

At T≥12 call a zero anywhere or a defined winding other
than −1 an event. We predict three results.

1. **Visibility at fixed energy.** An event at any such T
   needs B>10²⁸. We give a stronger bound increasing with
   T, and one growing without limit as T approaches a tick.
   These are necessary bounds, with the small primitive
   ceiling above.
2. **Sharp cost at a fixed late time.** Choose any
   sufficiently late T outside the ticks 4πℤ. At the
   upper real-part zero p of U(T) near 2π put

       b = Im U(T,p),     A = exp(αT)b,     K = 32 A⁵/(25 L).

   Take separate infima of B for a zero and for a changed
   defined winding. Predict **both** are asymptotic to
   K/δ³ as δ tends to zero. The power and constant are
   part of the prediction. A single tall spike could cost
   more than two shorter ones.
3. **Direction.** Define V₀ below. If V₀≠0, for some
   η>0 and all sufficiently small δ the only possible
   changed winding with δ³B≤(1+η)K is −1+sign V₀.
   If V₀=0, predict instead that **every** fixed integer
   apart from −1 has infimum asymptotic to K/δ³. We expect
   such times in every sufficiently late cycle. This tests
   the possibility that each extra loop has to cost extra
   energy in the leading term.

Every answer can use a different P. The sharp limits are
for fixed T,d and requested integer, with no common error
claim as these vary. At ticks there are no events by 293.
No new trajectory or numerical pilot. The exact agreement
in the second prediction and the direction claims depend
on the proofs below.

## The price of a vertical displacement

Write R=(max P−min P)/2. The increasing function

    g(v)=sign(v)|v|^(5/2)

has derivative (5/2)|v|^(3/2). On each of the two arcs
between a minimum and a maximum, the total variation
of g(P) is at least g(max P)−g(min P). This difference
is smallest at fixed R when the two extrema are ±R,
since the derivative increases with distance from zero.
For R>0 that minimizer is unique. Thus by Cauchy–Schwarz

    4 R^(5/2) ≤ TV(g(P)) ≤ (5/2) √(L δ³) √(2B),
    δ³B ≥ 32 R⁵/(25 L).                                     (1)

At T the free term Z has imaginary part

    exp(−αT)[P(x+T)−P(x−T)]/2.

The remaining field in 293 consists of a continuous wave
of winding −1 and minimum radius above .001, plus an error
of at most 1144δ². Since .001−1144δ²>1/1001, straight
interpolation to that wave shows an event needs
sup |Z|>1/1001. In particular R>A₀=exp(αT)/1001.
This strengthens the convenient 1/2000 test of 293.

Put Δ=dist(2T,Lℤ). If Δ>0 the two arguments of P split
the ring into arcs of lengths Δ and L−Δ. At a point
giving |Z|>1/1001 the change on each arc exceeds 2A₀
in absolute value. Cauchy–Schwarz separately on both
and (1) give

    B > max{32 A₀⁵/(25 L δ³),  2 A₀²/[Δ(1−Δ/L)]}.             (2)

The first term already exceeds 10²⁸ at T=12, δ=2⁻⁴².
The second implies distance from every tick greater
than 1/(2500 B) since Δ is twice the distance to the
nearest tick and exp(6) > 1001²/2500. Neither inequality
asserts existence when the bound is exceeded.

## What the two arrivals must do

Fix T as in prediction 2. Throughout the sharp limit all
implicit constants may depend on T. By [326](../326-uniform/)
Re U(T) has just two zeros ±p. At p the slope a=Re U_x(T,p)
and b are positive. At −p the corresponding values are
−a and −b by reflection. Take the small fixed upper and
lower windows around these zeros as in [306](../306-pair/).

Use the two arriving displacements

    f = exp(−αT) P(x+T)/2,     h = −exp(−αT) P(x−T)/2.

At p put X_j(s)=p+j(T−s) and

    L_j = −j ∫₀ᵀ Re U(s,X_j(s)) Im U(s,X_j(s)) ds,
    Q_j = −j exp(αT)/2 ∫₀ᵀ exp(−αs) Re U(s,X_j(s)) ds.
    H(f,h) = b+f+h,
    V(f,h) = a+L₊ f+L₋ h+Q₊ f²+Q₋ h²,
    V₀ = V(−b/2,−b/2).

The real field differs from Re U by O(δ) everywhere,
even for unbounded peaks, by (1) of 306 and its proof.
For bounded f,h and x approaching p, (Im u, Re u_x)
equals (H,V) up to o(1). Near −p it equals
−(H(−h,−f),V(−h,−f)) up to o(1). Indeed reflection
exchanges the L values and exchanges and negates the Q
values. The height estimate alone also works without the
boundedness restriction.

Call a position a candidate if Re u vanishes and either
Im u≤0 in the upper window or Im u≥0 in the lower one.
For small δ a zero is a candidate. A changed winding
also requires a candidate. To see this, close each new
window arc with the reversed original one and straight
end segments, as in 306. All other portions deform back
safely by the real-part bound. In the upper correction
count crossings of the negative imaginary ray, in the
lower one the positive ray. Only candidates contribute.
If there are none the correction is zero. Each transverse
upper candidate contributes sign Re u_x, each lower
candidate its negative, when the winding is defined.

Every candidate approaches the corresponding original
zero, so at each one |f+h|≥b−o(1). Thus R≥A−o(1).
This and (1) prove both sharp lower bounds.

### Can the cheapest change repeat?

Consider any sequence of events with δ→0 and
δ³B≤K+o(1). All the inequalities leading to (1) must
saturate in the limit. Hence R→A, the two extrema
converge to ±A, and TV(g(P))→4 A^(5/2). Indeed the
bounded variation and R→A>0 bound both extrema, and
the minimizer in (1) is unique. At each upper candidate
the incoming P values in order must approach −A and A.
At each lower candidate they approach A and −A.

Two positions with P approaching the same extremum
must approach each other on the ring. Otherwise both
connecting arcs have length bounded below on a subsequence.
Both contain a point with P→0 by the cube bound. One arc
contains the opposite extremum and so costs at least
4 A^(5/2)−o(1) in variation, the other at least
2 A^(5/2)−o(1). This is impossible.

Consequently candidates in **both** windows would require
both p+2T and p−2T to equal −p modulo L at this fixed T.
By 326 this double collision is impossible since p>2π
and p→2π at late times. This argument permits either
single collision.

Between two candidates in the same window the arrivals
stay uniformly near the same extrema. Indeed the short
arc between the two positions translated by +T has
endpoints approaching one extremum in value. Its
complement contains an arrival approaching the other
extremum, since Δ>0 is fixed. The complement already
uses 4 A^(5/2)−o(1) variation. The translated short
arc therefore has variation o(1). Repeat with −T.
It follows that Re u_x tends uniformly between the two
candidates to V₀ above or −V₀ below.

If V₀≠0 this contradicts Rolle's theorem. So for a
changed winding just one candidate remains and its
contribution is sign V₀. This proves the asserted
strict gap to every other changed winding. Otherwise
we could take a sequence of counterexamples with
η,δ both tending to zero.

## Attain the cost

Use two smooth compact profiles F₊ and F₋ on the line.
At a trial center y near p form two pulses of width
scale w by setting

    P(y+jT+wz) = −j A F_j(z),        j=±1.

Periodize and remove the Fourier projection through d
including the mean. The supports before removal are
disjoint for small w since Δ>0. Write

    I = Σ ∫ |F_j|³ dz,     D = Σ ∫ |F_j′|² dz,
    w = (1−ξ)L δ³/(A³ I),    0<ξ<1.

The removed projection is O(w) in sup norm. The cube
norm before removal is (1−ξ)^(1/3)δ, so for small δ the
ceiling holds by the triangle inequality. Projection
can only reduce the squared derivative integral. Thus

    δ³B ≤ A⁵ I D / [2L(1−ξ)].                               (3)

Use fixed profiles first, then let their costs approach
the optimum and ξ tend to zero. The limiting profile
for each pulse is F(z)=(1+|z|)^(−2). Its cube integral
is 2/5 and squared derivative integral is 8/5, yielding
exactly K in (3) at ξ=0. Smooth compact approximations
with value one at zero and decreasing on each side
where positive suffice. For example replace |z| by
√(z²+λ²)−λ and multiply by a smooth even cutoff equal
to one up to radius 1/λ and zero beyond 2/λ, decreasing
between. Use a fixed cutoff shape at this scale.
Both integrals converge by dominated convergence, using
the original decay rates up to constant factors.

In the target window x=y+wz the arrivals are
f=−b F₊(z)/2 and h=−b F₋(z)/2 up to O(w).
At T the other copies of the pulses are near y±2T.
For y→p they miss the upper crossing. At most one can
hit the lower crossing by 326. Keep each profile bounded
by 3/2. Even on a hit the height change is at most
3b/4+o(1) there, preventing any lower candidate. If
the two copies coincide away from the crossings the real
part stays away from zero there. This treats the two
types of overlap separately. The argument would fail
at a double hit on the lower crossing.

**A zero.** Use identical smooth approximations and
multiply both by a scalar t between 1−γ and 1+γ with
0<γ<1/4. Use the largest possible I,D for (3) and the
width, uniformly in t. At x=y the height is
Im U(T,y)−bt+o(1). Choose a small closed interval of y
about p where |Im U(T,y)−b|<bγ/2 and Re U(T,y) has
opposite signs at the ends. On the (y,t) rectangle
the two real-part edges and the two imaginary-part
edges now have opposite signs for small δ. The boundary
argument of 293 gives a zero. Taking γ to zero recovers
the same limiting cost.

**A changed winding for V₀≠0.** Use t=1+γ, with γ
small. Adjust y in the same way to make Re u(T,y)=0
by continuity. Such centers tend to p. The height at
y is strictly negative. Any other upper candidate must
be inside the profiles where tF₊=tF₋≥1−o(1).
Between that point and y the same inequality holds by
monotonicity. Both arrivals there are therefore within
bγ/2+o(1) of −b/2. For small γ and then small δ
the real slope has the strict sign of V₀ throughout,
ruling out any second candidate. This gives the claimed
winding and cost.

## Can extra loops be free in the limit?

At every sufficiently late time at least one of |Q₊|,|Q₋|
exceeds c exp(αT) for one common c>0. Indeed J at the two
opposite angles of [312](../312-regions/) has no common
zero. Use compactness and uniform convergence of both
integrals as in 326. The L values are O(T), a stays
bounded and b stays away from zero. If V₀=0 this forces
Q₊+Q₋=O(T), so |Q₊−Q₋| grows at least as fast as a
positive multiple of exp(αT). The derivative of V in
direction (1,−1) at the balanced values is

    L₊−L₋−b(Q₊−Q₋) ≠ 0.

Since H has derivative (1,1), we can prescribe H and V
independently near zero by the inverse function theorem.

These times do occur. In each late cycle V₀ is positive
at offsets π and 8π and negative at 4π and 5π. This uses
the two Q signs at each fixed offset, including the ticks,
from the signed integrals of 312. Both Q terms dominate
the L terms and have the same sign at each of these
offsets. The crossing position and integrals are
continuous. Hence there is at least one non-tick root
in each of the intervals (π,4π) and (5π,8π).

### Fit the loops into the tip

Fix a nonzero integer m, put μ=sign m and take the smooth
approximations above with t=1. Change them only on a
z interval centered at zero of length
4|m|λ+(2|m|+1)cλ where 0<c≤1. At these ends the
original profiles have value 1+O_m(λ) strictly below
one and derivative O(1). Elsewhere outside this interval
the target height is strictly positive with a positive
margin for each fixed λ.

For each of |m| loops prescribe the following two pairs
of values (H,V) by the local inverse, keeping each pair
constant for length 2λ in z.

    (−λ, μλ),    (λ, −μλ).

These require both profiles to stay within O_T(λ) of
one on the constant pieces. Join adjacent pieces
smoothly over lengths cλ, including both joins to the
unmodified profiles. All joins are convex blends with
cutoffs flat at their ends. Along each, V=O_{T,m}(λ)
with bound independent of c. Choose c small enough that
their combined absolute horizontal travel is below λ²/4.
The derivative of each profile remains O_{T,m,c}(1)
because the values being blended differ by O_{T,m}(λ).
The extra costs in I and D are O_{T,m,c}(λ).

Use horizontal coordinate Re u(T,x)/w. At the left end
of the modified interval tune this coordinate to −μλ²
by translating y. Indeed [299](../299-transient/) gives
Re u−Re U=O(w) for these fixed compact pulses, uniformly
in y. Writing y=p+ws, the scaled coordinate is
a(s+z_left)+O(1)+o(1) with the O(1) bound independent
of s, and the Taylor error tending to zero for any
bounded range. A large enough fixed range of s and the
intermediate value theorem suffice.

At fixed λ the vertical position and horizontal derivative
in z converge uniformly to H,V respectively as δ→0.
Each constant piece travels 2μλ² below zero or −2μλ²
above, returning to the initial side on each loop.
On the joins the horizontal coordinate retains the
intended sign with absolute value at least λ²/2 for
small δ. Only the lower pieces cross the negative
imaginary ray, each exactly once in direction μ.
There are no other candidates. Thus the winding is
−1+m. Letting λ and ξ tend to zero in (3) proves
sharpness for every such fixed m. This gives no uniform
bound on the required smallness for unbounded m.

## Checks before scoring

Use standard Python with integers and fractions in
`energy.py` and independently in `check.py`. No input
tables. The earlier trajectory certificates and proofs
are still required.

### Which budgets exclude a change?

Check the constants in (1) and (2), including the
1/1001 margin and the tick distance. In `budgets.csv`
set δ=2⁻ʲ for j=42,52,62. For each j set the energy
budget to 10^m for

    m = 0, 24, 26, 28, 29, 30, 40, 60, 80, 100.

Save j,m and the first integer T≥12 at which the first
term of (2) reaches this budget. It then rules out any
event at all real times from T on. Certify both that
comparison and failure of this test at T−1 if T>12.
This is the first integer for a sufficient guarantee.
The true last possible time of an event is separate.

Use 3.14159<π<3.14160 by alternating arctangent sums
at 1/2 and 1/3. For the exponential use the Taylor sum
of exp(5/4) through degree 32 and raise to T. Independently
use exp(5T/4) through degree 512 for T≤160. Include
twice the first omitted term for the upper bound after
checking the ratio. Require all decisions resolved,
T≤160 and monotonicity in both budgets. For j=42
predict T=12 through m=28, then T=14 at m=29,
16 at m=30, 34 at m=40 and 145 at m=100.

### Try alternative profiles

Use two isolated profiles of shape (1+|z|)^(−p),
scaled to heights 2a²/(a²+b²), 2b²/(a²+b²). Here
a,b are model integers. Their sum of heights is two.
Try p=1,2,3,4,6 and

    (a,b) = (1,1), (2,1), (3,2), (5,4), (1,2).

Compare equal widths 1,1 to widths 1/a,1/b. The latter
minimize the product ID at fixed heights and p by
Cauchy–Schwarz on the two terms of each sum, since
the respective terms scale as height³ times width and
height² divided by width. Save p,a,b, width rule,
I,D and the ratio 25 ID/64 to the predicted optimum
in `profiles.csv`. These are limiting profiles on the
line before smoothing. Compute I,D by integrating
powers on each half-line. Independently change variable
to the profile height to obtain both integrals. Require
ratio one only when p=2 and a=b, strictly greater
otherwise. Require strict improvement with adjusted
widths at unequal heights and equality at equal ones.
Predict the best p apart from 2 to be 3 in each group.

### Internal controls

* For the upper crossing at p=2π+D with D=0, 1/10
  or 2⁻⁸⁰, use T=2π+sD for s=0,±1. Check both
  reflected positions relative to −p as in 326. With
  balanced pulses of height 1/2 and lower height −1,
  the lower height must stay negative at every positive
  D even on a single hit. At D=0 require both images
  hit and the height test fail.
* At model a=1/4, b=1, L₊=L₋=0 take both Q equal
  to 64 then both equal to −64. Check the respective
  signs of V₀, also after reflection below, and their
  contributions to winding. Then set Q to (−65,64)
  and its reverse. Require V₀=0 and the 2 by 2
  derivative invertible there. For each of the four
  sign pairs and λ=2⁻¹²,2⁻⁴⁰ solve the linearized
  system for changes giving H=±λ and V=±λ. Require
  the true H,V to have the requested signs with absolute
  errors below λ/10. Independently check by eliminating
  one variable via the height equation. When forced
  to keep f=h near −1/2 the two outputs must have
  the same sign for nonzero H. Try the same heights
  and require failure of both opposite-sign requests.
  This checks why independent control is needed.

Report each failed guess separately. A failed estimate
leaves the claims depending on it open. No finite
profile comparison or model slope test establishes
the infimum for actual waves. The upper bounds need
the limiting constructions and the lower bounds
must hold over arbitrary smooth launches.
