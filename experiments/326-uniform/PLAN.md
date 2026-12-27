# 326 · Does the clock work at every late time?

Choosing a fixed offset in each cycle gives the map in
[316](../316-boundary/). Moving the offset can produce a
different answer near four boundaries, as [323](../323-transition/)
proved. What if the offset tracks a tick or a midpoint so
closely that two pulses meant to act separately meet?

## Predictions

Use the continuous damped wave on the ring of length 8π,

    u_tt + u_t/2 = u_xx + (1−|u|²)u,
    u(0,x)=1,    u_t(0,x)=i[2 sin(x/4)+sin(x/2)+P_x(x)].

U denotes the solution with P=0. Keep all launch coefficients
through any fixed finite index d≥2. Allow smooth real periodic
P with no peak limit. As in 323 choose T first and then any
sufficiently small positive ceiling on (mean |P|³)^(1/3),
at most 2⁻⁴². Each answer can use its own P. A zero leaving
winding undefined is possible away from ticks in the range
considered. Each launch eventually keeps −1 by [293](../293-forecast/).

Predict a **single finite starting cycle** after which the
following map works at **every** time. We still allow the
ceiling to depend on T. We do not give that starting cycle.
Use θ=(2π+T)/4 modulo 2π and the roots a,b of [312](../312-regions/).
Apply the first matching rule.

1. At a tick T in 4πℤ the only winding is −1.
2. In the four fixed small neighborhoods of θ=a,b,a+π,b+π
   use the five rows of 323 with the actual thresholds at T.
3. Outside those neighborhoods use the following table.

| Angle | All defined windings |
| --- | --- |
| a<θ<b | −1, 0, +1 |
| a+π<θ<b+π | Every integer ≤−1 |
| All other angles | Every integer |

This includes times chosen to make an image hit another
crossing exactly. We predict **four such times per late
cycle**, two near each midpoint. The alternative is an
additional restriction at such times. We also predict
**explicit** sufficient cycles
for selected offsets without waiting for an unspecified limit.
At both T=8πk+π and T=8πk+5π predict the table already works
for every k≥3. This part can be tested independently of the
argument for all times.

These predictions use the earlier signs, the estimates through
time 72 and the new calculations of 323. No new trajectory
or numerical pilot.

## Why the exceptional positions matter

Take disjoint small fixed neighborhoods as in 323, missing
all multiples of π/2. On the compact remainder both J(θ)
and J(θ+π) in 312 have magnitudes uniformly bounded below.
By [299](../299-transient/) and 316 the original wave U has
two simple real-part zeros, p near 2π and −p, with p>2π
for all sufficiently late times. Uniformly off the four
neighborhoods the two weighted integrals at p approach the
two J values for the current angle. The error is bounded by
the uniform tail plus sup |J′| times |p−2π|/4. Thus the
two coefficients Q₊,Q₋ of 299 have the required signs
and magnitudes ≥c exp(T/4) with a common c>0.

For the restricted arcs [306](../306-pair/) now gives the
exclusions for every sufficiently late T, since L₊,L₋ are
O(T) and the slopes and heights converge. At each T take
spatial windows as small as needed. The real part has a
positive absolute minimum outside the windows for that T.
All pulse and error choices follow the choice of windows.

For attainment the possible difficulty in 299 or 306 is that
a pulse aimed at p along sign j=±1 also appears at p+2jT.
An image can meet p itself only at a tick, handled by 293.
It can meet −p only when T approaches an odd multiple of
2π as cycles increase, since p→2π. Indeed 2p+2jT must be
zero modulo 8π. These times are in the region allowing all
integers, with Q₊<0<Q₋ by 312. Thus in the two restricted
regions the images miss the crossings for every sufficiently
late non-tick time. This also holds for pulses aimed at −p
by reversing the signs. A tiny positive separation suffices
for 306 even if no common separation is available.

In the remaining region the opposite Q signs give every
integer by 299 unless an image hits −p. At most one of
p+2T and p−2T can hit −p. If both did then 4T would be
zero modulo 8π. Away from ticks both images would be
p+4π, forcing p=2π in this neighborhood. This contradicts
316 at late times. We treat the single collision next.

In fact these collisions occur. Write D(T)=p−2π and let
T₀ be either exact midpoint in a late cycle. Close to T₀
the condition for sign j is exactly

    T−T₀ + jD(T) = 0.

The left side is strictly increasing since D′→0 by
[320](../320-moving/). At opposite small fixed offsets
it has opposite signs since D→0. Each sign has one
collision, before T₀ for j=+1 and after for j=−1.
The other image misses the lower crossing by exactly
4D(T). Outside these midpoint neighborhoods a collision
with the other crossing is impossible in late cycles.
This proves the count of four for images aimed at p.
For pulses aimed at −p the signs exchange at the same
four times.

## Separate the crossings with a weak pulse

Fix a late time with one collision. Let j be the **free**
sign, so p+2jT misses both crossings. We first adjust the
launch to move the two real-part zeros by different amounts.
This preliminary wave must retain the opposite Q signs.
Displacing both zeros together would accomplish nothing.

Use a smooth real bump φ supported in (−1,1), |φ|≤1,
equal to one near zero. Choose a nonzero real level f.
For a trial center z in a small fixed neighborhood of p,
periodize the pulse

    2j exp(T/4) f φ((x−z−jT)/h)

and remove its Fourier projection through d. Denote the
result by P_z. Let u_z be its wave. Make the trial window
small enough that the other image near z+2jT misses both
crossings. We will take f small at fixed T, then h small.
The removed part is O(h) and the primitive norm O(h^(1/3))
uniformly over z. Use less than half the ceiling.

With Z_z the free wave of 299 and C_z=u_z−U−Z_z, we have
sup |C_z|=O(h) on [0,T]. Indeed Z_z is bounded there and
its spatial absolute integral is O(h) by its support and
the removed projection. Use the forced wave estimate of 299.
All constants can depend on T,d,f and the chosen bump.
The real part of Z_z is zero. For small f and then h the
full field is uniformly close to U because sup |Z_z| is
bounded by a constant times |f| at fixed T. The real slopes
at time T are uniformly close by (1) of 306, since the
incoming displacements are O(|f|)+O(h) and all coefficients
are bounded at fixed T. Thus there are still exactly two
simple zeros r₊(z),r₋(z) near p,−p, with heights and slopes
of their original signs, and winding −1. The Q signs at
the upper zero persist by continuity of the ray integrals.

Write A=Re U_x(T,p)>0. Choose the small f so that

    v=A+L_j f+Q_j f² ≠ A.

This is possible since Q_j≠0, and v stays positive.
At the ends of the trial interval Re u_z(T,z) has opposite
strict signs since its real change is O(h). Continuity gives
a center z_h with r₊(z_h)=z_h. Such centers converge to p.
By (1) of 306 the real slope at this zero tends to v.
At the lower zero the slope tends to −A because neither
image of this preliminary pulse reaches that window.

### Why the two roots move differently

Differentiate in z keeping y=x−z fixed. In these coordinates
Z_z is independent of z because translations commute with
the finite Fourier projection. Write C for the translated
C_z and Ũ(t,y)=U(t,y+z). With G(w)=(17/16−|w|²)w the forcing
in the zero-data equation for C is

    G(Ũ+Z+C)−G(Ũ).

For each h the derivative C′ in z exists by smooth dependence
as in [309](../309-clock/). Its forcing is

    DG(Ũ+Z+C) C′ + [DG(Ũ+Z+C)−DG(Ũ)] Ũ_x.

On the fixed bounded range the second term has spatial
absolute integral O(h) by the Lipschitz bound for DG.
The first costs a constant times sup |C′|. The same
cone integral inequality as for C now gives sup |C′|=O(h).
This avoids any factor 1/h from differentiating the pulse.

At either root r=r₊ or r₋ differentiate the real zero
condition in these coordinates at y=r(z)−z. Since the
real slopes stay away from zero,

    r′(z) = 1−Re U_x(T,r)/Re (u_z)_x(T,r) + O(h).

At z_h the upper derivative therefore tends to 1−A/v≠0
and the lower one to zero. If the centers at z_h still
give the collision, a sufficiently small change in z
breaks it, since the derivative of r₊−r₋ is nonzero.
The free sign remains clear by taking h small and using
continuity. Center the loop construction of 299 at the
upper root of this fixed preliminary wave. Both images
now miss both roots, both Q signs persist, and widths
can shrink to fit the remaining ceiling. Every integer
is therefore possible even at the original collision.

This completes the argument for a common starting cycle.
It covers every choice of T in every later cycle. It does
not choose one primitive, width or positive error allowance
for use at all those times.

## Explicit bounds at selected times

Here the aim is a finite starting k for the restricted sets
and the two-way loop construction away from image collisions.
The earlier compactness proof does not supply one. We give
a separate estimate without an effective bound on P beyond
the usual requirement of a sufficiently small ceiling at T.
Use spatial means for all L² norms.

### Get a uniform spatial slope after 72

The unnormalized physical energy of U starts at 10π.
Thus ‖U_x‖²≤5/2. Some point has radius at most 2 by
the potential term. To reach radius 5 would cost at least
√2 times the integral of s²−1 from 2 to 5, exceeding 10π.
Hence |U|<5. From time 20 we use |U|<9/5 and energy
below .939 by 312, giving ‖U_x‖<.275.

For y=U_x write

    y_tt+y_t/2−y_xx+y = F = ∂_x[(2−|U|²)U],
    E²=‖y_t+y/4‖²+‖y_x‖²+(15/16)‖y‖².

Differentiate and integrate by parts. Then E′≤−E/4+‖F‖,
with the integral bound extending through E=0. We have
E(0)=1/2. The derivative eigenvalues 2−r² and 2−3r² at
radius r bound ‖F‖ by 73√(5/2)<116 at all times, and by
7.72·.275<17/8 after 20. Hence E≤464 always, and after 72

    ‖U_xx‖ ≤ E ≤ 17/2 + 464 exp(−13) < 9.

Put V=U+ρ exp(−ix/4) with ρ=√(15/16). From 316 at
and after 72 with H≤.0000085,

    sup |V|≤12H,      ‖V_x‖≤d₀=(1.08+1/(4·.23))H.

Indeed rotation adds the quarter of the field norm.
Also ‖V_xx‖<10, so sup |V_x|²≤d₀²+8π·10 d₀<.07²
by the one-dimensional inequality in 316.

Take windows of radius .01 around ±2π. Outside these
windows |Re U|≥ρ sin(.0025)−12H>0. Inside the upper
window Re U_x>.16, Im U>1/2 and Re U_x<1. Use the
opposite signs below. These follow from sin(.0025)>.002,
cos(.0025)>.99, ρ>.96 and the preceding bounds. Thus
the two required crossings exist uniquely.

### Bound the incoming slopes throughout the windows

Use T≥78 and require the full angle windows of radius
1/400 about θ and θ+π to lie in signed **value** arcs
of 312. Each absolute J margin there exceeds .005.
The angular allowance covers the varying position
throughout the spatial window, with reflection for the
second path. Write w=exp((T−78)/8)≥1. Then

    |Q_j| ≥ (.005 exp(T/4)−7.2)/2 > 500000 w²,
    |L_j| ≤ 20·25/2 + (T−20)(9/5)²/2 ≤ 350 w.

Use exp(18)>60000000, exp(1.5)>4, the tail estimate
of 312, |Re U Im U|≤|U|²/2 and w≥1+(T−78)/8.
The weighted integrals have the same signs as the J values.

At fixed T choose the smallness in (1) of 306 to make
the error coefficient below 1/32. With both Q positive
above, the real slope there is bounded below by

    .16−1/32−350²/[2(500000−1/32)] > 0.

This completes each square separately. With both negative
above, at any nonpositive height the displacement norm
z from 306 obeys z²≥1/32. Divide the upper slope bound
of 306 by z². It is at most

    33 + 8·350 w − (500000 w²−1/32) < 0.

The reflected rules hold below. Thus the table follows
by 306 if the images miss both windows. The opposite
sign case uses 299 directly. For the offsets tested
below, outside 2πℤ in time the distance from 2T to
4πℤ is at least π/2. This exceeds the combined window
radii, so all shifted images miss. The argument for
these explicit cases needs no strictly positive displacement
of the upper root from 2π.

## Tests before scoring

Use standard Python and exact integers and fractions in
`uniform.py` and independently in `check.py`. Read only
the [arcs](../312-regions/arcs.csv), [capture bounds](../316-boundary/capture.csv)
and [thresholds](../323-transition/thresholds.csv).
Require the five sign and derivative certificates including
the 5/4 slope budget, the strict displacement sign at 72
and the signed W tests and positive shifts for both roots
of 323. Rely on the earlier proofs and full replays.

* Check the explicit estimates by rational inequalities,
  including the physical energy, derivative bounds, slope
  errors and both slope tests of 306 for all w≥1. For π
  use 3.14<π<22/7, deriving the lower bound as in 170
  with the two alternating arctangent sums. For exponentials
  use lower bounds from finite positive sums.
* In `cutoffs.csv` use each k=2,3,4 and each j=0,…,31 at
  T=8πk+jπ/4. Each passing test must cover that k and
  **every larger k at that offset**. Save k,j, the two
  angular indices in units of π/16 reduced modulo 32,
  and the result. In order, use `tick` at multiples of
  4π, `early` if 3.14(8k+j/4)<78, `image` at odd
  multiples of 2π, then `arc` if either angular interval
  misses full containment in a signed value arc. Form
  the intervals by multiplying the reduced indices by
  the π bounds divided by 16 and adding ±1/400. Otherwise
  record `three`, `negative` or `all` as in the table
  from the two signs. The middle three codes `early`,
  `image`, `arc` leave this finite bound open.
* Require `three` at j=4 and `negative` at j=20 for
  k=3,4. Predict 2,25,28 certified offsets respectively
  including ticks. At k=4 predict exactly j=8,15,24,31
  unresolved. These guesses use the published brackets.
  Test monotonicity of all certified results. In the checker
  use integer comparisons after clearing denominators and
  derive the incoming indices from the two path origins.
* In `collisions.csv` use artificial p=2π+D with D=0,
  1/10,2⁻²⁰,2⁻⁸⁰. Take T=mπ−sD for m=2,6 and s=±1.
  Represent positions by the rational coefficient of π
  modulo eight and the rational offset. For D>0 require
  collision of sign s only, with distance 4D to the
  lower crossing for the other image. D=0 must hit on
  both signs and leave the free-path test unavailable.
* For D>0 use A=1/4, Q_j=−64j and L_j=j on the free
  sign j=−s. Test f=1/64,1/128 in that order. Require
  v>0 at both levels. Predict the first gives no movement
  in the limiting derivative test. The second gives
  |1−A/v|>1/100. In the table record m,s,D, the number
  of hits, free sign, distance, both slopes v and both
  limiting upper derivatives. Leave the last six entries
  blank in the double hit. Independently check the
  distances from both images and solve the differentiated
  zero equation for each slope.

Reject each miss separately. A failed source condition
leaves the result depending on it open. No explicit bound
on a pulse width or on the first cycle of the full map
follows from these tests. The collision rows check the
geometry and the limiting slope argument at model values.
The proof must handle the nonlinear preliminary wave.
