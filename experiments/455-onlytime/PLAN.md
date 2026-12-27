# 455 · Was that the only time to look?

[452](../452-native/) supplied a
golden time. Now allow **any one
time**, any constant brightness
threshold and a fixed radial push.
When could that choice work for
all sufficiently large counts?

## Predictions

Keep exactly the equation and pure
initial twist of 452, radius R=5/2.
Write v for the inward speed.
Replace −5/4 in the initial velocity
by −v, with v any fixed real.
At time t>0 take one brightness
Iₙ and say Fibonacci if Iₙ>H. Fix
t,v,H before seeing n. Let

    α=(3−√5)/2,     T=πRα,     U=πR(1−α).

* With v=5/4 as in 452, eventual
  exact recognition requires t=T
  and H=exp(−T/2). No error margin
  assumption is needed here.
* With v free, require a positive
  **scaled margin**

      M=liminf n² sₙ(Iₙ−H),

  where sₙ is +1 for Fibonacci and
  −1 otherwise. Predict that only
  T and U can work, H must be
  exp(−t/2), and there is one open
  speed interval per time. Predict
  the intervals overlap.
* With v=5/4, predict **no time or
  threshold** makes this one bright
  signal recognize the primes for
  every sufficiently large count.
* Predict a unique best v at each
  time. The best margin at T beats
  the one at U by a factor between
  2½ and 3. At T the best margin
  improves on speed 5/4 by over 30%.

The margin concerns brightness
error. Position does not matter.
We assume exact launch and timing
and allow finitely many wrong calls.
The finite checks of 452 for the
small counts apply only to that
particular experiment.

## A speed correction

Use 452's signed amplitude a and
y=exp(t/4)a. Write

    k=n/R,       E=exp(−t/2),        b=1/4−v,
    d=17t/32−3(1−E)/4,               c=b+d,
    G=5(1−E)/16,    P=b²+G,          f=π/(R√5).

For fixed t,v and growing n,
[452's energy and force estimates](../452-native/PLAN.md#a-single-oscillator)
give

    Iₙ = E y²,                   y² ≤ 1+O(k⁻²),
    y′ = −k sin(kt)+c cos(kt)+O(k⁻¹),
    n²(Iₙ−E) = R² E [B−y′²] k²/Q,
    Q=k²−17/16+E(1+y²)/2,        B=P+O(k⁻¹).              (1)

Indeed the energy gives y²≤
1+(b²+1/2)/(k²−17/16) throughout.
On this fixed time interval the
force is bounded, so y=cos(kt)+O(1/k)
by integration, including the initial
velocity term b sin(kt)/k. Replace
y by that cosine inside both the
force and energy integrals. The
nonconstant frequencies after taking
products contribute O(1/k) by parts.
The constant factors are 1/2 for
the linear force, 3/8 for the cubic
and 3/8 for the fourth power. These
give d and G as in 452. Keep k²/Q
explicit since y′ can grow like k.

## Why only two times survive

Write θ=t/(πR). A threshold above
E eventually rejects every count.
A threshold below E accepts counts
with bounded gaps. Indeed y differs
from cos(πθn) by O(1/n). For rational
θ use multiples of its denominator.
For irrational θ use the [small-step
argument in 451](../451-fibclock/PLAN.md#why-every-other-setting-fails)
to get arbitrarily close to whole
turns with a finite bound on gaps
for each chosen tolerance. Fibonacci
gaps grow without bound. Hence H=E.

For acceptance, (1) forces bounded
y′, so θn is within O(1/n) of an
integer. Apply this to all late
Fibonacci terms Fⱼ, with F₀=0,F₁=1.
The nearest integers eventually
obey the same recurrence since their
recurrence errors are integers
tending to zero. Run it backwards
to j=2,3. The two consecutive pairs
from Fⱼ and Fⱼ₋₂ are (1,2) and
(0,1). Thus the nearest integers
have the form pFⱼ+qFⱼ₋₂ eventually,
for integers p,q. Divide by Fⱼ:

    θ=p+qα,       αFⱼ−Fⱼ₋₂=(−1)ʲ βʲ,      β=(√5−1)/2.

The error identity and Fⱼ βʲ→1/√5
follow from the Fibonacci recurrence.
In (1) on the two parities, y′²
tends to (c±q f)². Acceptance requires

    |c|+|q| f ≤ √P.                                         (2)

For A=|q|≥2 take arbitrarily late
Fⱼ divisible by A, possible since
the recurrence permutes pairs modulo
A. Then n=Fⱼ/A lies off the list
eventually. Indeed αn differs from
Fⱼ₋₂/A by a term tending to zero.
Consecutive Fibonacci terms are
coprime, so Fⱼ₋₂/A is at least 1/A
from any integer. Yet θn is within
βʲ of an integer. Thus the upper
limit of |y′| is at most |c|+f/A,
strictly below √P by (2). These
outsiders would be accepted.

If q=0 then θ is a positive integer.
The same squared speed limit c²
holds on all counts, so M cannot
be positive. For v=5/4 even
exact acceptance of all late terms
is impossible since d≥17πR/32−3/4>3,
c=d−1 and P<2. For other speeds
this leaves the noiseless case
c²=P open.

Now |q|=1. The counts 2Fⱼ are
eventually off the list since they
lie strictly between Fⱼ₊₁ and Fⱼ₊₂.
Their y′² limits are (c±4f)². Use
the smaller for rejection, giving

    |c|+f ≤ √P ≤ |4f−|c||.

Hence |c|≤3f/2 and √P≤4f−|c|.
Then d≤|c|+|b|≤4f<3, so θ<1.
Only α and 1−α remain. The check
at U for v=5/4 below violates (2)
strictly, ruling it out even with
no margin requirement.

## Could a different time pick out primes?

Keep exactly the push v=5/4.
If H>E there are eventually no
bright readings. For H<E there
are infinitely many bright even
counts. Use n=2l and the same
near-return argument on 2θ.

At H=E integer θ gives eventual
darkness as above. For noninteger
θ, (1) implies any sufficiently
large bright prime p has an integer
m with |θ−m/p|≤K/p² for some
fixed K. The fraction must be
in lowest terms since it cannot
be an integer this close to θ.
In N≤p<2N all these fractions
lie within K/N² of θ. Distinct
primes give distinct fractions
at least 1/(4N²) apart by cross
multiplication. Thus there are
at most 1+8K such primes in
the interval.

Taking N through powers of two,
the sum of reciprocals of bright
primes converges. This cannot
cover all late primes. Indeed
the product over primes p≤N
of 1/(1−1/p) contains the harmonic
sum through N upon multiplying
geometric series, by integer
factorization. Its logarithm is
bounded above by twice the sum
of 1/p over those primes since
−log(1−x)≤2x for 0≤x≤1/2.
The harmonic sum diverges by
grouping in powers of two, so
the prime reciprocal sum diverges.

This exclusion uses one snapshot
and one bright-above-threshold
rule for this launch. Other
measurements can use more of
the evolving field.

## The speed intervals

At these two times, whenever
|c|≤4f, predict

    M=R² E min(P−(|c|+f)², (4f−|c|)²−P).                    (3)

Both values are attained as limits
by the sequences above. To check
that there is no worse outsider,
take any such subsequence with
bounded |y′|. Other subsequences
with |y′| tending to infinity give
unbounded positive signed gaps.
Write m nearest to αn and ε=αn−m.
Then ε=O(1/n). By [the integer
gap](../452-native/PLAN.md#why-fibonacci),
|ε(√5 n+ε)|≥4. Thus the lower
limit of |k sin(kt)| is at least
4f. The lower limit of |y′| is at
least 4f−|c|, proving (3).

Write

    u(x)=[G−(d+x)²]/[2(d+x)].

Predict the precise speed interval
for M>0 to be

    1/4−u(f) < v < 1/4−u(4f).                                (4)

The necessary strict comparisons
are P>(c±f)² and P<(c±4f)².
Each difference is affine in b
since the squares cancel. Taking
the plus signs gives (4). Check
that at b=u(f) we have 0<c<3f/2
and at b=u(4f) we have −3f/2<c<0.
Then at either endpoint all three
other comparisons are strict.
Interpolation proves sufficiency.
At equality M=0, leaving the
eventual noiseless call open.

For the optimum, the first entry
of the minimum in (3) decreases
strictly with b since d>f. The
second increases for c<0 and
decreases for c>0 since d<4f.
At T predict 2(d²+G)<17f². At
c=0 the first entry is smaller,
so take the unique intersection
to its left. At U predict the
reverse inequality and take c=0.
The predicted best b values are

    T   [2G−(d−f)²−(d+4f)²]/[2(2d+3f)]
    U   −d.

## Checks before scoring

Use two rows of `tests.csv`, T then U:

    clock,t,d,G,f,slow,fast,best,margin,old

Use clock 0 for T and 1 for U.
Give the lower and upper speeds
in (4), best speed, best M and
M at v=5/4. Give all quantities
except clock in units of 10⁻⁹
rounded down. Check the inequalities
used above, including strict
violation of (2) by v=5/4 at U,
and the predicted gains.
Predict best speed between 1.63 and
1.66 at T and between 2.13 and
2.16 at U.

Use both clocks in order, with
v=j/8 at j=0,…,24 in each. Save
50 rows to `controls.csv`:

    clock,j,margin,passes,f40,f41,d40,d41

Check |c|<4f throughout. Give M
in the same units as above, and
one for passes when M>0 else zero.
Predict exactly j=8,…,14 pass
at T, j=12,…,18 at U. Predict
j=13 and j=17 give the two best
margins on their respective grids.

The final four columns report the
brightness call at F₄₀,F₄₁ and
twice those counts, one for yes
and zero for no. Predict all
four right exactly on passing
rows and a wrong call somewhere
on each other row. Also predict
each of the four actual scaled
signed gaps lies within .00003
of its own limiting value.

Use (1) to certify these four
finite decisions. For k≥100, t≤5
and |b|≤3, y²<1.001 and

    |y′+k sin(kt)−c cos(kt)|≤64/k,
    |B−P|≤30/k,         1≤k²/Q≤1+2/k².

Indeed with C=17/16 and A=1.001
the integrated cosine replacement
bound from 452 becomes
J/k with J=15+25CA/2, from the
pointwise (3+CAs)/k. The two
errors above cost at most
(2CJ+2)/k and (A³J+1)/k. Propagate
these bounds at each finite count.
The two decisions use y′² so the
common sign from removing whole
half swings is irrelevant.

* The driver uses direct rational
  intervals, Machin's formula,
  integer root and the exponential
  series. Apply (3), (4) and the
  predicted optimal speeds. Use
  βʲ for the finite angular error
  and Taylor bounds on sine and
  cosine at the tiny residual.
* The independent checker uses
  dyadic bounds, bisection for
  roots, the angles atan(1/2)
  and atan(1/3) for π and the
  reciprocal exponential. Compute
  the four affine signed limits,
  intersect their positive intervals
  and maximize their lower envelope
  by checking intersections. Use
  the actual counts and nearest
  integers at θn to bound the
  finite speeds directly.

Use standard Python. No input
tables or new trajectory fitting.
Require certification of all
floors, signs and comparisons.
Keep all misses. Undecided cells
or disagreement leave those claims
open. Check every row by default
and offer extra reporting under
`--details`.
