# 348 · Can two ordinary looks recognize Fibonacci numbers?

In [302](../302-scales/) a camera combined many spatial
frequencies chosen from the Fibonacci sequence. Try two
directions instead. Use an angle made by a known two-turn
wave and a short wait on the unknown wave.

## Model and predictions

Take a positive integer count n. Write e(x)=exp(2πix)
and ‖x‖ for distance to the nearest integer. Keep the
rotating branch of [345](../345-unitclock/), at radius
one with the initial direction at the origin set to 1.
The wave at position x in laps after t scaled cycles is

    e(nx−t νₙ),     νₙ=2(√(1+n²)−1).

Use the two arrows

    A=e(−nα),      V=e(−νₙ/2).

The first is a launch reading at position −α modulo
one. The second is at the origin half a cycle later.
The distances of their directions from zero in turns are

    u=‖nα‖,        v=√(n²+1)−n=1/(√(n²+1)+n).

Indeed 0<v≤√2−1<1/2. Use α=(√5−1)/2 first. Then
the position is the golden angle (3−√5)/2 in laps.

* Predict **u<√5 v exactly for Fibonacci counts**.
  The simpler u<2v should work too. Neither rule
  needs a supplied table, range or value of n.
* Predict a similar rule for sequences starting 0,1
  with each next term h times the last plus the
  preceding one, for any positive integer h.
  Fibonacci has h=1 and Pell has h=2. We will change
  the position and multiplier explicitly.
* Predict one total brightness from two separately
  mixed channels also recognizes each list.
* On 1 through M predict sharp orders for three
  errors taken separately. Independent angular errors
  can be of order 1/M. Errors in setting position and
  time must shrink like 1/M². Additive brightness
  errors also need order 1/M². We give sharp lower
  limits for the scaled tolerances.

Preparatory reasoning included trying an entire tick
at the origin and a half tick with no multiplier.
The first wraps at n=1 and the second ties at n=2
for the golden angle. The construction and proofs
below precede the tests. No pilot computations or
external input tables.

## Which part supplies the golden angle?

The two-turn reference at the origin has direction
e(−ν₂/4)=e(−α) after a quarter cycle. Use its direction
as a position on the ring, with a common origin, scale
and orientation. This conversion requires calibration.
It could be done in advance or by placing the camera
at the angle calculated above. Preparing the reference
and transferring its direction are additional operations
beyond two looks at the unknown wave.

For general h take

    D=h²+4,       α=(√D−h)/2,       α²+hα=1.

For Pell a one-turn reference after half a cycle gives
α=√2−1 with the same sign convention. Both references
use radius one. More generally the rate of one turn
at radius R is 2R(√(R²+1)−R) per scaled cycle. Take
R=h/2 and time 1/h cycles to get the desired direction.
Only this reference changes radius. We choose the
count, radius and time to match the recurrence. The
cloud has no rule requiring it to select h=1.

## The integer gap between the two groups

Let m be the nearest integer to nα. These angles are
irrational since D lies between consecutive squares
(check h=1 separately). We have 0≤m≤n. Define

    K=|m²+h mn−n²|=u(m+(h+α)n),
    B=4 if h=1,      B=min(h,4) otherwise.

In particular K>0 and |K−√D n u|=u². We claim K=1
precisely on the recurrence and K≥B everywhere else.
Both 1 and B occur infinitely often.

### Which pairs give one?

For any pair n≥m≥0 with K=1 and m>0, replace
(n,m) by (m,n−hm). The signed quadratic expression
changes sign. The new second entry is (m²±1)/n.
It is nonnegative and at most m if n>m, since
m²+1≤m(m+1). Equality n=m forces n=m=h=1 and
also leaves a valid pair. The sum decreases by hm.
We must reach (1,0). Reversing the steps gives

    (n,m) ↦ (hn+m,n),

the required recurrence. Conversely these pairs
always give K=1. For n≥2 the error 1/[m+(h+α)n]
is less than 1/2, so m really is nearest. At n=1
the nearest choice is 1 when h=1 and 0 otherwise.
Both cases give K=1.

### How far is the next group?

For h=1, four times the signed expression equals
(2m+n)²−5n². Squares modulo five are 0,1,4, ruling
out both signs of 2 and 3 for the expression itself.

For h≥2 suppose K<h. When m>0 the new second entry
n−hm cannot be negative. Otherwise

    K=m²+n(hm−n)≥m²+hm−1≥h

since 1≤n≤hm−1. Nor can n−hm be at least m, which
would give K=n(n−hm)−m²≥hm². Thus descent still
works until m=0, when K is a square. This proves
the gap.

For K=4 start the forward recurrence at (2,0).
For K=h start at (1,1). Use the applicable start
for B. The error m−nα is multiplied by −α at each
step, so eventually the second entry is nearest.
This gives infinitely many examples at K=B.

## Two directions and a sharp multiplier

Use the strict test

    u < c v,      c=(1+B)/√D.

For K=1 and n≥2,

    √D u/v ≤ (1+u²)/(n v) ≤ (5/4)(1+√5/2) < 3.

At n=1 use u≤√2−1 for all h, giving the upper
bound [1+(√2−1)²] (1+√2)=2√2<3. For the other
counts √D u/v≥2(K−u²)≥2B−1/2>B+1. This proves
the rule, including at h=1 where c=√5. Both bounds
also allow c=2 for h=1.

For Fibonacci, the single full tick at the origin
gives distance 2v from zero when n≥2. At n=1 it
gives 1−2v<u and comparing u to that distance fails.
The plain half-tick test u<v fails just at the tie
n=2. Here u=v=√5−2. At n=1 compare directly. On
Fibonacci n≥3, u≤1/(√5 n−1/2)<v, since
√5−1/6>1+√(1+1/9). Every other count has u>2v.

### Independent setting and reading errors

Hold the radius fixed here. Allow arbitrary signed
errors, independently on the two arrows. A common
budget ρ gives phase errors up to aρ and bρ in
turns respectively. Take

* a=b=1 for errors in reading the directions,
* a=n and b=νₙ for errors in setting the launch
  position in laps and the later time in scaled
  cycles. Keep the other coordinates exact.

We require a strict gap on both labels. The sharp
threshold at input n is

    p = |u−cv|/(a+cb),
    R_n = max(p,(v−1/(2c))/b)   if u<cv,
          max(p,(u−c/2)/a)      if u>cv.

Use ρ<R_n. Indeed the first distance can move anywhere
in [u−aρ,u+aρ] clipped to [0,1/2], and similarly for v.
On a true match the earliest tie needs both u+aρ≥c(v−bρ)
and 1/2≥c(v−bρ). On a nonmatch both u−aρ≤c(v+bρ)
and u−aρ≤c/2 are necessary and sufficient. This accounts
for wrapping even at small counts.

Denote these two thresholds by E_n and P_n in the
order given, and their minima on 1,…,M by E(M), P(M).
For fixed h put G=(B−1)/(2√D). Predict

    liminf M E(M)  = G/(1+c),
    liminf M² P(M) = G/(1+2c).

In fact n v→1/2 and νₙ/n→2. For fixed K we have
n u→K/√D since u≤K/(√D n−1/2). Along K=1 and
K=B the scaled gap n|u−cv| thus tends to G, with
the clipping terms inactive eventually. All other
nonmatches have u≥B/(√D n+1/2), so cannot decrease
the lower limit. This proves the limits first with
n and the individual thresholds. Passing to minima
preserves them. Finitely many earlier positive thresholds
cannot matter asymptotically, and n≤M gives the lower
bound on the remaining terms. Take M along a sequence
attaining the individual lower limit for the reverse.
The scaled minima stay bounded above as well because
successive target counts grow by a factor at most h+1.

Among constant multipliers giving a strict correct
answer for all counts this c maximizes **both** lower
limits. Any such multiplier s must have

    1/√D ≤ s/2 ≤ B/√D

by the two sequences. Their limiting gaps bound the
respective lower limits above by the smaller of
s/2−1/√D and B/√D−s/2 divided by 1+s or 1+2s.
The first quotient increases and the second decreases.
Equality of the numerators gives c.

The reference also needs accurate settings. A
transfer error ε in its position changes the first
phase by up to nε. At fixed h the reference has
constant positive frequency and constant nonzero
radius derivative at the chosen setting, since
∂νₙ/∂R=2(√(R²+n²)−R)²/√(R²+n²). Small independent
errors in its time or radius therefore produce a
position error of comparable order. These require
order 1/M² control too. Indeed setting the first
position alone costs phase nε and the limiting gaps
above are reached with both distances small, so
moving u to cv costs just |u−cv|/n in position there.
For the unknown wave, a radius error at fixed scaled
time 1/2 likewise has phase cost of order n times the
radius error by the same derivative. Each simultaneous
error must share the remaining margin. We assume no
special cancellation between the clocks.

## One total brightness from two channels

Add the intensities from two separate interference
measurements. Store the first if needed. Define

    S_n = 9D |1+A|² + 100 |1−V|² − 36D
        = 4[100 sin²(πv)−9D sin²(πu)].

Predict a match exactly when S_n>0. This uses one
final number, two channels, a calibrated direction
and fixed gains for each h. Combining the two complex
signals coherently before squaring could add cross terms.

For K=1 we have

    √D n sin(πu) ≤ (1+u²) sin(πu)/u ≤ π.

Indeed sin(πu)/(πu)≤1−π²u²/6+π⁴u⁴/120≤1−u² for
0≤u≤1/2 by the alternating series. Meanwhile n sin(πv)
is at least sin(π(√2−1))>0.95. The product n v
increases and sin(πv)/v increases as v decreases,
by concavity. For the last inequality use
√2−1>2/5 and cos(π/10)≥1−π²/200. Thus
√D sin(πu)/sin(πv)<10/3.

For K≥B we need the reverse inequality.

* For h≥3, if u≥v then the ratio including √D is
  at least √13. If u<v use concavity to bound it
  below by √D u/v≥2B−1/2.
* For h=1 use sin(πu)≥2u and sin(πv)≤πv. This gives
  a lower bound (2/π)(2B−1/2)>10/3.
* For h=2 every nonmatch has n≥3. Then
  u/v≥4/(√8+1/6)>4/3 and v<1/6. So
  sin(πu)/sin(πv)≥(4/3)[1−(2π/9)²/6] by monotonicity
  and the cubic lower bound for sine. Multiplying
  by √8 gives more than 10/3.

For absolute error on the final score, the sharp
strict margin is J(M)=min_{n≤M}|S_n|, M≥1. Predict

    liminf M² J(M) = 44π² if h=2,    64π² otherwise.

Along any sequence where n²|S_n| is bounded, n u
is bounded by sin(πu)≥2u, so K stays bounded. Pass
to a fixed K. The limiting signed scaled score is
4π²(25−9K²) by the small-angle limit. The smallest
magnitude is attained at K=1 or B, giving the
constants above. The same argument about prefix
minima and successive target counts applies here.

## What else could the same precision buy?

Given the range in advance, the single exact launch
direction already determines n. For a difference
1≤d<M the separation ‖dα‖ is at least 1/(√D M+1/2)
by the integer gap. Some two directions are within
1/M by ordering them on the circle. Thus nearest
direction decoding also takes order 1/M angular
precision, with an accurately set position. Its
decoder must know the range or have another way to
resolve the count. The two-look rule compares the
two readings directly, without a range-dependent
decoder. The half-cycle reading alone also determines
n ideally, but successive values v_n−v_{n+1} decrease
to zero like 1/(2n²) by differentiating √(1+x²)−x.
Thus reading the count at the origin alone takes
order 1/M² angular precision. These are different
tradeoffs from [302](../302-scales/), whose structured
mask permits a fixed output error. Nothing prevents
generating the list by addition if n is already known.

## Tests before scoring

Use standard Python in `golden.py` and independently
in `check.py`, no input files. Use h=1,2,3,4,8.
Keep integers and rational enclosures. Save noninteger
quantities rounded down in billionths. Compare every
field and row count. Leave any unresolved rounding,
comparison or disagreement open. Record each missed
guess separately.

### Two ways to check the arrows

Use at least 192 fractional bits for square roots,
recognizing perfect squares exactly. Enclose each
arithmetic operation outwards. The driver uses
α=(√D−h)/2 and v=√(n²+1)−n. The checker instead
uses α=2/(√D+h) and v=1/(√(n²+1)+n). Verify the
nearest m and K in both. Check the reference identities
by substituting the two small counts and the general
radius in the rate formula. Use the recurrence
independently of K for the intended labels.

The driver evaluates the sine squares in S_n. The
checker uses 2[100(1−cos(2πv))−9D(1−cos(2πu))].
Use alternating Taylor bounds, for example through
indices 31 and 32 starting at index zero for sine,
and 39 and 40 for cosine. On the required intervals
the tails decrease since the arguments are at most
π/2 and π respectively. One can also bound the
effect of argument uncertainty by its width using
the derivative bound one.

For π/4 use 4 atan(1/5)−atan(1/239) in the driver
and atan(1/2)+atan(1/3) in the checker. The tangent
addition formulas give tangent one, and both angles
lie between zero and π/2. For instance twice the
first arctangent has tangent 5/12 and four times
has tangent 120/119. Use the alternating arctangent
series with 128 and 129 terms, obtained by integrating
the geometric expansion of 1/(1+x²).

For the budgets the driver can use the formulas for
R_n. Independently check the threshold by the two
extreme choices of angular errors, clipping each
distance to [0,1/2]. For instance bracket it by
trial budgets certified on either side. A zero
margin is the boundary. Check the corresponding
light threshold by the absolute signed score.

### All counts on a growing range

For every n=1,…,4096 at each h require both decisions
correct, K=1 exactly on the intended list and K≥B
off it. Require both direction budgets strictly
positive. At h=1 check u<2v separately. Require
exactly the stated exceptions for u<v and u<‖νₙ‖,
resolving u=v at n=2 by the identity above.

In `limits.csv` save h, M, number of distinct positive
targets through M, the three scaled margins M E(M),
M² P(M), M² J(M) and the count giving each minimum.
Use M=16,64,256,1024,4096. Require each winning
count certified by the interval comparisons. Predict
for each row and each margin separately that its
winning K belongs to {1,B}. Also predict at every
row that M E(M) is less than twice its limiting lower
value. These test for oscillations between sparse
examples.

### Approach the sharp constants

In `examples.csv` take three families at each h.

* `small` uses every n from 1 through 16, indexed by n.
* `target` starts from (1,0).
* `next` starts from (2,0) if B=4 or (1,1) otherwise.

For the latter two use the first entry of the pair
after j=4,8,12,16 forward steps, indexed by j. The
checker can use the scalar recurrence with the first
two entries specified by the starting pair. Require
the intended K=1 or B respectively. Test both signs
and all the same controls as for the full ranges.

Save h, family, index, n, nearest m, K, membership
(1 for yes), u, v, n E_n, n² P_n and n² |S_n|.
At each j≥8 predict each of those last three scaled
values within 1% of its **own** limiting value.
For the two direction budgets use G/(1+c) and
G/(1+2c). For the light use 4π²|25−9K²|.

These finite comparisons challenge the proposed
settings and the approach to the limits. The general
claims require the integer gap, the measurement
model and the arguments above.
