# 504 · Two field readings instead of a derivative

[499](../499-array/) can read any positive count
at three sites at one time. Its sensor measures
a derivative with no upper limit on its range.
Can we instead take two samples of the complex
field at each site?

## A known ceiling

Use [499's damped ring and smooth launch](../499-array/PLAN.md#one-reading-per-site)
with integer 0≤n≤N and known integer N≥10,000.
Let T=.1, R=5/2, k=n/R and h=1/N. At each
site x, sample u at the two spacetime points

    (T−h, x−h),    (T, x).

A moving sensor may follow this path at wave
speed. For each pair compute the scalar

    D = |exp(T/4)u(T,x) − exp((T−h)/4)u(T−h,x−h)|/h.

The complex samples in each pair need a common
phase and scale. We need no phase comparison
across sites. Allow the following errors.

* A common shift of both positions in a pair
  by at most .01 in physical distance, different
  for each pair.
* At each sample, additional independent errors
  up to .00002/N² in time and in position.
* A complex measurement error of magnitude
  at most .0002/N per raw field sample.

Use the nominal times in the damping correction.
For inversion replace [499's scalar m(q)](../499-array/PLAN.md#one-reading-per-site)
by

    G(q)=sinc(qh)m(q),     sinc(z)=sin(z)/z,   sinc(0)=1.

At each site choose q in [.15,.4N+.25] giving
the closest G(q). Allow a further .00001 error
in this inverse. Let b be the mean estimate.

* When n≥1 take three equally spaced sites
  and round Rb to the nearest integer.
* If n may be zero take four equally spaced
  sites. Return zero when b<.256 and otherwise
  round Rb to the nearest integer.

We predict exact recovery under these bounds.
This uses six or eight complex samples in total.
The ceiling sets the spacing and the required
precisions. All claims use the known physical
time scale and the stated launch family.

## Averaging the traveling derivative

Write y=exp(t/4)u, P(x)=exp(i[kx+ψ(x)]),
d=ψ′. Then |d|, |d′|≤1/4. Write Jₜ(q) for
[499's integral](../499-array/PLAN.md#follow-one-traveling-derivative)
with upper endpoint t and put

    Hₜ(q)=−1+iq+Jₜ(q),    m(q)=|H_T(q)|.

For any 0≤t≤T and X=x+t, the argument of 499
bounds the **complex** error

    |(y_t+y_x)(t,x)−P(X)Hₜ(k+d(X))| < .000345.

It also gives |Jₜ|≤.045, |∂q Jₜ|≤.0133,
|∂t Jₜ|≤.45. Absorb any common spatial shift
into x. With X=x+T and q=k+d(X), the unperturbed
sample difference divided by h is the average
of y_t+y_x at (T−s,x−s), 0≤s≤h. Here the
slope changes by at most s/2 and

    |P(X−2s) − P(X)exp(−2iqs)| ≤ s²/2.

Replace the traveling derivative in the average
by P(X)exp(−2iqs)H_T(q). Changing H costs at
most (1.0133/2+.45)s. The phase replacement
costs at most (.4N+.25+1.045)s²/2. The resulting
average has length G(q). Thus

    |D−G(q)| ≤ .000345 + (.50665+.45)h/2
                          + (.4N+1.295)h²/6 < .0004.          (1)

This estimate is uniform even for counts near
the ceiling. Omitting the sinc factor would
leave a fixed relative bias as N increases.

## Clock and detector errors

For small excursions beyond T use 499's disk
bound |y|≤1.01 up to .101. Indeed exp(−.101/2)>.95,
π/(2×.101)>15, and the replacement constant
1/4+.101/6+.45/2 stays below .492, giving
1.003+.492×.101²<1.01. Integrate along both
families of characteristics. Each of |y_t±y_x|
is at most 1+.4N+.25+.101×.45. It follows
that |u_t|, |u_x|≤.401N, including the term
from the damping factor.

Since exp(T/4)<1.026, the total error in D
against G(q) is below

    .0004 + 1.026(4×.401×.00002 + 2×.0002) < .00085.         (2)

The four timing and position errors here are
after translation by the common shift per pair.

## Stable inversion

G is even. On 0≤q≤.4N+.25 we have 0≤z=qh≤.401.
Use sinc(z)=∫₀¹cos(uz)du. Thus sinc(z)≥1−z²/6
and 0≤−sinc′(z)≤z/3. Hence

    G′(q) ≥ (1−z²/6)m′(q) − m(q)z/(3N)

whenever m′≥0. For q≤.15, [499's derivative
estimates](../499-array/PLAN.md#why-the-inversion-is-stable)
give (m²)″/2≥(1−.0133)²−1.06×.005>.96.
Since m′(0)=0 and m≤1.06, we have
m′(q)≥.96 q/1.06. This proves G′>0 for
0<q≤.15.

For .15≤q≤1 use m≤2.045, z≤.0001,
m′>.088 and m′>.18 when q≥.25. For q≥1 use
m′≥1/√2−.0461−.0133>.647 and m≤.401N.
Combining these bounds gives

    G′>.087 for q≥.15,   G′>.179 for q≥.25,
    G′≤1.0133 throughout the nonnegative interval.

The last bound uses m′≤1+|∂q J_T| and the
decreasing sinc factor. Projection to the
allowed range cannot increase error for
positive counts. Their slope error is below
.00085/.087+.00001 < .00979. Apply [499's
spatial averaging bounds](../499-array/PLAN.md#why-the-inversion-is-stable),
including the common shift in each pair.

    |b−k| < .185 + .0025 + .00979 < .2     at three sites,
    |b−k| < .131 + .0025 + .00979 < .144   at four sites.

Thus even n=1 gives b>.256 at four sites.
For n=0 we have |q|≤.25, so monotonicity
and (2) give b≤.25+.00085/.179+.00001<.256.

## How closely must the samples match?

These obstructions concern only the **scalar
lengths D**. The individual complex readings,
if retained, might distinguish the launches.

For pure counts N−1,N take a common scalar
report at every site within 10⁻⁹ of
G(.4N−.2). By (1) and the upper derivative
bound, this differs from either exact length
by at most

    .0004 + .2×1.0133 + 10⁻⁹ < .204.

**Field precision.** With raw errors .103/N
per sample and exact times and positions we
can shift both corrected endpoints along the
chord in opposite directions. D can move by
at least .206 in either direction here. Thus
these reports are possible for both counts.

**Spacetime precision.** Now use perfect field
values and keep the last endpoint fixed. Move
the earlier endpoint along the same diagonal
from h to l with |l−h|≤1/N². First give that
point its actual damping correction. Its
chord length divided by h is

    L(l)=|∫₀ˡ v(s) ds|/h,   v(s)=(y_t+y_x)(T−s,x−s).

Here v(s) differs from iq P(X−2s) by at most
1.045 from the exact characteristic integral,
since q is constant and the force is bounded
by .45. For s,r between 0 and l the angular
gap of the leading terms is at most
2q(h+1/N²)<.801. Therefore

    Re[v(s) conjugate(v(r))]
        ≥ q²(1−.801²/2)−2×1.045q−1.045².

This bound is positive. Integrate in s and
use |v|≤q+1.045 to bound the derivative of
the length. For .3999N≤q≤.4N,

    L′(l) ≥ [q²(1−.801²/2)−2×1.045q−1.045²]/[h(q+1.045)]
           > .26 N².

At each extreme the length shifts by at least
.26. Returning to the nominal damping correction
costs at most .26/N, by |y|≤1.01 and
|exp((l−h)/4)−1|≤1.01|l−h|/4. The intermediate
value theorem permits the common report on
both launches. This uses correlated time and
position errors of size at most 1/N² at the
earlier sample. Thus for the scalar protocol,
the two sufficient error orders in N cannot
be improved uniformly by changing the decoder.

## Checks before calculation

As in [499](../499-array/PLAN.md#checks-before-running)
construct **possible** reports. These are tests
of bounds and inversion, with no PDE mesh.
Use X/R=2πj/M for j=0,…,M−1. Floor G(|q|) to
nine decimals, then add the bias to every
length. For biases of magnitude at most .000005,
(1) bounds the difference from the true length
by .000405001. With no jitter the two raw
errors .0002/N permit at least
2×.0002×(1+(.1−.0001)/4)>.000405001.
For the large-error controls use the two
separate ambiguity constructions above.

Use these columns in both tables.

    N,n,other,sites,profile,bias_nano,r0,r1,r2,r3,
    q0,q1,q2,q3,first,answer,plain

Give lengths r and biases in billionths.
Invert each length to the adjacent lower
millionth of slope. Give slopes q in millionths.
All trial reports should be strictly within
the unclipped range. Calculate first from site
zero and answer from the mean of the stored
slopes, rounding ties upward. Leave unused
cells blank.

* In tests.csv use M=3 and n in order
  1,2,5,13,34,144,1597,10⁴,10⁶,10¹²,10¹⁸,
  with N=max(10⁴,n). Use 499's pure launch,
  ±.26 sin(2θ), ±.1 sin(3θ) in that order,
  positive before negative. For each use
  bias_nano equal to −5000, 0, 5000.
  Predict all 165 answers correct. Expect 66
  misses with only the first estimate, exactly
  the second harmonics. On the four pure
  zero-bias cases with n=N, also invert the
  report using m alone to the lower millionth,
  and give the resulting count as plain.
  Predict all four undershoot by at least 2%.
* In controls.csv take four sites and n=0,1,5,10¹²
  with N=max(10⁴,n). Take ±.26 sin(2θ), positive
  first, with the same three biases. Predict
  all 24 answers correct.
* Then take N=10⁴,10⁶,10¹²,10¹⁸ in order.
  At each ceiling take two pairs of counts
  n=N−1, other=N. First use 499's two opposite
  sites with slopes k+.2 in common. Second
  use the two pure counts at three sites
  with the same reports under larger errors
  as above. Finally include 499's zero and one
  pair at N=10⁴ with three sites and common
  slope magnitude .249. Use zero bias in all
  nine pairs. Predict each returned count
  matches one launch and fails for the other.

Use standard Python with 499's respective
support modules `array.py` and `check.py` or
their staged copies `source499.py` and
`replay499.py`. Compute sinc independently
by series and by interval-bounded sine. Verify
the analytic inequalities, report floors and
inverse brackets by rational bounds. Check
all rows by default. Use `--details` for the
breakdown. Record any missed forecasts.
