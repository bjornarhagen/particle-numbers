# 487 · Which small counts work without a clock?

Test [482's first peak](../482-height/)
and [485's count of returns](../485-lap/)
on the original nonlinear wave at
small counts. Here the launch has
**no phase ripple**. That allows
an independent argument covering
every pure count from nine upward
for the second rule. Compare this
to 485's more general guarantee,
which starts at 100 million.

## Which events count

Use the pure launch of [452](../452-native/)
at n≥5. Write R=5/2, k=n/R.
The field is f(t)exp(ikx) with

    f″+f′/2+(k²−1)f+f³=0,     f(0)=1,   f′(0)=−5/4.

All sites see the same raw brightness
I=f². We only use the order and
heights of events. Let Hⱼ be the
jth peak after launch. The tests use
exact readings. Keep both rules
unchanged even outside their earlier
proven count ranges.

* For 482 wait for .25, .75 and
  .25 again. With h the maximum
  between the last two, round

      R [A/(1−h)−L/A],    A=π/2,   L=π²/8+25/16.

* For 485 wait for .004, then
  repeatedly .01 and .004. With
  T=πR, F=exp(−T/2), a=T/4,
  stop at the first return j
  whose maximum between those
  two levels falls below F exp(−a/j).
  Give j−1. As a control replace
  the threshold by bare F.

For the raw equation put v=f′/k.
The energy

    v²+(1−1/k²)f²+f⁴/(2k²)

decreases since its derivative is
−v². Its initial value is
1+17/(16k²). Thus |f|,|v|<1.30
for k≥2. The angle of f−iv starts
between zero and π/2. Its derivative

    k + [fv/2−(1−f²)f²/k]/(f²+v²)

is between k−1/k−1/4 and
k+1/k+1/4. Uniqueness excludes
f=v=0 at any finite time. Hence
zeros of f and v alternate forever.
Each v zero gives one peak, f
vanishes between peaks, and I
is strictly monotone between
these extrema. The peak heights
strictly decrease by the energy
identity. If a high gate is missed
at a peak, it can never be reached
again. We record that as a stall.

## All pure counts from nine

For n≥9 set λ=√(k²−17/16),
h=1/λ, q=λt, E=exp(−hq/2)
and f=exp(−t/4)Y(q). In this
section primes denote q derivatives.
Then

    Y″+Y=−h² E Y³,       Y(0)=1,    Y′(0)=−h.

Put Y−iY′=ρ exp(iθ). The energy
and angle equations are

    (ρ²+h² E Y⁴/2)′=−h³ E Y⁴/4,
    θ′=1+h² E ρ² cos⁴θ.

In particular ρ²≤M=1+1.5h².
In the opposite direction integrate
the energy and subtract the potential
term. Since ∫₀^q E(r)dr=2(1−E)/h,
we have ρ²≥M−h²M²/2. At a peak
θ=jπ−atan(h/4), starting from
θ(0)=atan h. Then Y′=hY/4, so
ρ²=(1+h²/16)Y². Since h²<.085,

    1<Y²≤M

at every peak. Integrate θ′ to
bound the peak time tⱼ. Define
b=atan h+atan(h/4). Then

    jπh−(1.25+2M)h²≤tⱼ≤jπh−bh,
    1+h²/2≤kh=√(1+17h²/16)≤1+17h²/32.                     (1)

These are bounds on the actual
extrema. No time measurement is
needed.

Since nh²<.76 by monotonicity,
(1) gives

    tₙ≤T(1+17h²/32)<T+2a/n,
    tₙ₊₁≥T(1+1/n)+(T/2−1.25−2M)h²>T(1+1/n).

Thus Hₙ>F exp(−a/n), while

    Hₙ₊₁<F exp(−2a/n+1.5h²)<F exp(−a/(n+1)).

Also tₙ₊₁≤T(10/9)(1+17·.085/32)
<9.15, so Hₙ₊₁>.01. Every high
and low gate through that peak
is therefore reached. Earlier
heights are larger and their
thresholds smaller. This proves
that the 485 rule returns n for
every pure n≥9 with exact readings.

### Keeping 485's noise budget from 34

For n≥34, h²<.0055 and nh²<.185.
Allow any continuous brightness
report within .03/n in absolute
value. This error is below .001.
Monotonicity between zeros and peaks
prevents any extra .004 to .01
cycles under that error. All the
true peaks through n+1 are above
.017 by (1) since

    tₙ₊₁≤T(35/34)(1+17·.0055/32)<8.12.

Each reported maximum is within
.03/n of the true one. The recorded
part lies between consecutive zeros
and contains the true peak instant.

We have b≥1.24h by the cubic bound
on atan. Using (1) now gives

    tₙ≤T+3h²,      tₙ₊₁≥T(1+1/n)+.65h².

In units of F/n, the true gaps at
the last two decisions, taken in
the correct directions, satisfy

    n[Hₙ/F−exp(−a/n)] ≥ a−a²/(2n)−1.5nh²,
    n[exp(−a/(n+1))−Hₙ₊₁/F]
        ≥ a−1.175nh²−(2a²−an/(n+1))/n.

For the second use
Hₙ₊₁/F≤exp(−2a/n+1.175h²)
and 1−r≤exp(−r)≤1−r+r²/2 for r≥0.
Both lower bounds exceed .03/F.
This covers all earlier decisions
as before. It applies only to
the pure launches.

## Direct wave checks

Use the following 23 counts in order

    5,6,7,8,9,10,11,12,13,14,15,
    20,21,30,34,37,38,40,50,55,64,89,100.

Find all peaks through j=n+1 even
if one rule has already stopped
or stalled. In `tests.csv` give
one row per count

    n,first,shift,early,lap,bare

Give H₁ rounded down in units of
10⁻¹⁰, and the first-peak estimate
minus n rounded down in units of
10⁻⁹. Give this shift even if its
high gate fails. Give the exact
decisions from unrounded values
for 482, 485 and the bare control.
Use zero for a stall. If still
undecided through j=n+1 give −1,
distinct from a proven stall.

In `controls.csv` give

    n,j,time,peak,threshold,gap,flat

For 34,37,38,55 give all j=1,…,n+1.
For each other n give j=n−1,n,n+1.
Keep the order in n and then j.
Give the peak time in units of
10⁻⁸ and Hⱼ, F exp(−a/j), their
difference and Hⱼ−F in units of
10⁻¹⁰. Round all down. Times are
for checking the evolution only.

Predict the following. Keep any
misses including near gate changes.

* The early reader stalls through
  n=10 and reaches its high gate
  thereafter. Predict overcounts
  at 11,12,13 and correct counts
  from 30 upward on this list.
  Risk the stronger prediction of
  correct calls also at 20,21.
* For the lap reader predict stalls
  at n=5,6 and success at 7,8 as
  well as every larger listed count.
  Predict all last peaks below the
  adjusted threshold even if a
  high gate fails.
* For bare F predict correct calls
  for all listed counts from 34.
  In that range predict n²(Hₙ−F)
  in (0,.04), versus n times the
  adjusted nth gap in (.035,.041).
  Thus even if both work, bare F
  should have much less room for
  a brightness error.

## Certificates and two routes

Use independent standard Python
programs extending [452's residual
checks](../452-native/). Integrate
the raw equation only until the
required peaks are enclosed, with
a cap of 12 physical time units.
Use separate fixed-point Taylor
polynomials, retaining the full
residual in the original equation
including the high powers. Bound
an integral of each absolute
residual by summing the absolute
coefficients in the step fraction.
Use rational enclosures throughout.

The following error bound avoids
growth at the large linear frequency.
Use Euclidean length on (f,v).
The linear rotation contributes
zero to growth and damping is
nonpositive. While both fields
have absolute value ≤1.31,
the remaining slope in the second
component is ≤4.2/k in magnitude.
Since twice the product of the
two component errors is bounded
by their squared length, error
length grows at rate at most
2.1/k times itself plus residual
length. Thus multiply the initial
error plus integrated residual by

    exp(2.1·12/2)<2²⁰.

Require this bound below 2⁻⁴²
throughout. Since the exact
field has magnitude below 1.30
this excludes a first exit.

On each step the angle advances
by less than π. Certify the signs
of v at step ends and bracket
its sign changes with strict
opposite signs at both ends
of each refined interval. Thus
every counted zero gives exactly
one peak, and none are missed.
If the width in time is D,
the value of f at that peak
differs from the value at the
left endpoint by at most k²D²
because f′ vanishes at the peak
and |f″|≤2k² from the raw
equation. Add the wave enclosure
error before squaring.

The driver uses Taylor polynomials
for the second-order equation at
step 1/(4k), bisection for v
zeros, Machin's formula and direct
exponential series. The checker
uses first-order equations with
an extra squared-field variable
at step 1/(5k), Newton estimates
followed by strict sign brackets,
π from the arctangents of 1/2
and 1/3 and reciprocal exponentials.
Neither relies on convergence of
an unverified root iteration.
Check the scalar guards, peak
ordering, decisions and rounding.
Leave disagreements or inadequate
precision open. Compare all rows
by default and show additional
details under `--details`.
