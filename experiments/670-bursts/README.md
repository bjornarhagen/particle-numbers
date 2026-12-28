# 670 · A one-bit gain when flips come in bursts

**Averaging the flip rate can give
the wrong yes or no answer.** At
a fixed 3.85% flip rate, even the
best randomized parity bit cannot
beat 7/12. Let the rate move between
.2% and 7.5% with the same average.
With a rate change probability
of 1/2048 and a gate opening
probability of 1/256, the bit gains
about **.746 correct predictions
per million** in the long run.

That is a small mathematical
distinction. Its first 128 decisions
are worse than using no memory.
We derive the result from exact
probabilities. The bit never detects
or estimates a rate explicitly.

## Same program, same mean, different ordering

Use the [663](../663-coin/) laws
and actions. Observe d=s−q. A
fresh label s is uniform on −1,0,1
and independent noise q has weights
(1,16,6,16,1) in A or (4,4,24,4,4)
in B over −2,…,2, divided by 40.

    bit = false
    for each d:
        answer = sign(d)
        if bit and abs(d)==1: answer = 0
        if bit and d==0: answer = +1
        emit(answer)
        if odd(d): bit = false
        else if fresh_coin(p): bit = true

Start equally likely in either
law and independently at either
rate. After each query flip slow
and fast with probability J. Then
flip A and B with the resulting
rate. Use independent draws for
both, hidden from the reader.
The law and rate stay independent
at any one time. With J=1/2,
each new rate is independent of
the past. This gives exactly the
fixed-mean law process. At smaller
J the actual flips can cluster.

The table uses slow .002 and
fast .075. All entries are expected
extra correct decisions **per
million**, relative to 7/12,
rounded to three decimals. Startup
columns average from a blank bit.

| J | p | First 128 | First 4,096 | Long run |
| ---: | ---: | ---: | ---: | ---: |
| 1/2048 | 1/32 | −105.665 | −83.725 | −83.018 |
| 1/2048 | 1/256 | −2.605 | +.641 | +.746 |
| 1/2048 | 1/1024 | −.350 | +.477 | +.503 |
| 1/16 | 1/256 | −3.737 | −.553 | −.450 |
| 1/16 | 1/1024 | −.637 | +.173 | +.199 |
| 1/2 | 1/256 | −7.663 | −4.653 | −4.556 |

Longer runs of even observations
give more chances for the bit to
turn on. Those runs carry evidence
about the current law. When the
rate persists, the amount of that
evidence depends on more than the
average number of flips. Changing
the mean time between rate changes
can reverse the sign of the result.
Increasing the opening probability
too far also reverses it, since
short runs can then turn on the bit
too easily.

## Exact cutoff for the reader class

Allow any **fixed** transition
probabilities for the two parity
inputs and two bit states, with
fresh randomness independent of
the task. The output may depend
on the old bit and full d. There
is no clock as extra memory,
no stored random seed, feedback
or label stream. Let the initial
reader state be independent of the
environment. Compare long-run
expected accuracy averaged over
time. Assume

    0 ≤ Hslow ≤ Hfast ≤ 1/2,    0 ≤ J ≤ 1/2.

Define

    c = 1−2J
    σ = 1−Hslow−Hfast
    τ = Hfast−Hslow
    K(t) = t(25−12t) / [25(2−t)]
    h(k) = [1−σ−τ² k/(1−σk)]/2.

**Some reader in this class beats
7/12 exactly when h(K(c))<1/27.**
The simple program above with a
sufficiently small positive p
then works. Equality gives no
strict gain.

| Slow, fast | Critical J for any bit | For p=1/256 | For p=1/1024 |
| --- | ---: | ---: | ---: |
| .002, .075 | .143508 | .037259 | .113203 |
| 0, .075 | .358082 | .186275 | .307866 |

These are rounded boundaries.
J must lie strictly below the
corresponding exact value. For
the [667](../667-switchboard/)
rate pairs (.002,.20), (.005,.15)
and (.01,.30) even J=0 gives
h(K(1)) above 1/27. No reader in
this class can gain there for
any J in the stated range.

## Proof, part 1 · Eliminate the hidden rate

Use the transition probabilities

| Move | Even | Odd |
| --- | ---: | ---: |
| False to true | x | y |
| True to false | z | w |

Write aᵢ,bᵢ for true-bit probabilities
given A,B and current rate i.
Use the stationary time average
of the joint process. All four
environment combinations have
mass 1/4, including at J=0. Define

    uᵢ = (aᵢ+bᵢ)/2,     vᵢ = (aᵢ−bᵢ)/2
    U,V = averages over the two rates of uᵢ,vᵢ
    W,Z = half slow minus half fast for uᵢ,vᵢ
    T = 1−(x+y+z+w)/2,   D = (y+w−x−z)/10.

Under A and B the chance of even
is .6 and .4 respectively. Hence
the bit update alone takes

    uᵢ → (x+y)/2  + T uᵢ + D vᵢ
    vᵢ → (x−y)/10 + D uᵢ + T vᵢ.

Mixing rates leaves the averages
unchanged and multiplies the
differences by c. Then the law
flip multiplies each vᵢ by
1−2Hᵢ, equal to σ+τ in slow
and σ−τ in fast. Consequently
the balance equations are

    U = (x+y)/2 + T U + D V
    W = c (T W + D Z)
    A₀ = (x−y)/10 + D U + T V
    B₀ = c (D W + T Z)
    V = σ A₀ + τ B₀
    Z = τ A₀ + σ B₀.

Except for a frozen bit, T<1.
Eliminating W gives

    B₀ = k Z,    k = cT + c²D²/(1−cT).

Here −1≤k<1. Indeed T±D are
the coefficients on the old bit
probability under A,B, each in
[−1,1) since both parities have
positive mass. Thus T+|D|<1 and
c|D|/(1−cT)<1. Eliminating Z gives

    V = [σ + τ² k/(1−σk)] A₀.

This multiplier is 1−2h(k).
It lies in [0,1] since it increases
weakly in k and 0≤τ≤min(σ,1−σ).
When σ=1 it equals one directly.
For σ>0 it is strictly positive
since even at k=−1 it is at least
σ−σ²/(1+σ)>0. Therefore U and V
obey exactly the
constant-rate equations of 663
at H_eff=h(k). The pooled true-bit
probabilities are a=U+V and b=U−V.

This equality covers **stationary
bit and law probabilities for this
program**. Changing the program
can change H_eff. The observation
process still has the original
mean flip rate. Startup behavior,
longer histories and other readers
need not match a constant-rate
source at H_eff.

## Proof, part 2 · Why other bit programs cannot escape

By 663 the best actions are low
and high, the two outputs above.
True-bit high and false-bit low
earn an extra (a−2b)/8. The two
state margins a−2b and
(1−a)−2(1−b) sum to −1, so
only one can be positive. Rename
that state true when seeking gain.

First assume σ>0, so H_eff<1/2.
Write λ=H_eff/(1−2H_eff). The 663
balance equations give a−2b=N/L
with

    N = xw−6xz−14yz−6yw−6x²−13xy−6y²−25λ(x+y)
    L = 6(x+z)²+13(x+z)(y+w)+6(y+w)²
        +25λ(x+y+z+w).

The denominator is positive for
any nonfrozen bit. A gain requires
x,w>0. Unlike a fixed-rate source,
λ can depend on the update. We
must control that dependence.

1. **Remove y,z.** Let R=1−x−z
   and S=1−y−w. Then T=(R+S)/2
   and D=(R−S)/10. The derivatives
   of k with respect to R,S are

       (c/2)(1+q² ± 2q/5),    q=cD/(1−cT).

   Both are nonnegative. Removing
   y and z can only increase k
   and decrease λ. It raises N
   and lowers L whenever either
   removed probability was positive.
2. **Set w to one.** Now put
   p=x/w. A gain requires 0<p<1/6.
   Divide N and L by w² to obtain

       N/L = p(1−6p−25λ/w)
              /[6+13p+6p²+25(p+1)λ/w].

   At fixed p, T=1−(1+p)w/2
   and D=(1−p)w/10. Thus k(w)
   is convex. Its nonlinear term
   is proportional to w²/(a₀+b₀w)
   with a₀=1−c≥0, b₀=c(1+p)/2≥0,
   whose second derivative is
   2a₀²/(a₀+b₀w)³. As a function
   of k, λ has derivative

       −τ² / [2(σ−(σ²−τ²)k)²].

   This is nonpositive and
   nonincreasing since σ≥τ.
   Composing a decreasing concave
   function with a convex one
   gives a concave function.
   Thus λ(k(w)) is concave in w
   with nonnegative limit at zero.
   For c=1 use the continuous
   limit of the formula from w>0.
   For σ=1, λ is identically zero.
   It follows that λ(k(w))/w is
   nonincreasing. Setting w=1
   can only improve a positive
   margin or preserve it.
3. **Take rare gates.** We have
   reduced to x=p, y=z=0, w=1.
   Substitution gives k=K(c(1−p)).
   K increases on [0,1], also
   apparent from t/2+t²/[100(1−t/2)].
   So 1−6p−25λ decreases strictly
   with p. It can be positive for
   p>0 exactly when its limit at
   zero is positive, equivalently
   h(K(c))<1/27. The program
   with p=0 itself never gains.

For any specific 0<p<1/6 compare
h(K(c(1−p))) with (1−6p)/(27−12p)
instead. For the exact boundaries
in the table let b be that latter
value, using p=0 for the existence
limit. Put

    G = 1−σ−2b,       B = G/(τ²+σG).

In the tabulated cases G>0.
Solve 12t²−25(1+B)t+50B=0
for the smaller root, which lies
in (0,1−p). The critical J is
(1−t/(1−p))/2. K increases, so
equality itself earns no gain.

## Boundary and initial-state checks

* When σ=0 both rates are .5.
  The next law is independent
  of all earlier observations.
  H_eff=.5 and no bit helps. When
  both rates vanish, H_eff=0 and
  663 applies separately in the
  two permanent laws.
* A frozen bit may keep its
  initial value forever. It
  carries no information under
  independent initialization.
  If only one direction of bit
  change is possible, every step
  in the transient state gives
  at least a fixed positive
  chance of leaving, since both
  parities always occur with
  probability at least .4. The
  bit eventually becomes constant.
* A finite Markov chain admits
  stationary time averages even
  if periodic. In this problem,
  any limit of time-averaged
  joint probabilities must satisfy
  the balance equations by
  telescoping. The four environment
  weights remain 1/4 from the
  stipulated initial distribution.
  With both bit directions possible
  the pooled equations uniquely
  determine a,b since L>0 for
  H_eff<.5. At .5 the law is
  independent and the pooled
  bit has positive probabilities
  for both transitions. The
  eliminated coordinates are
  then unique by their nonzero
  denominators. This includes
  deterministic alternation.
* At J=0 the two permanent rate
  classes need not mix. The
  calculation refers to the
  specified ensemble, including
  equal weights for any permanent
  laws. It does not assert the
  same gain on one path or under
  arbitrary stationary mixtures.

## A grid can miss the gain

Take J=j/2048 and independently
choose x,y,z,w from 0,1/256,1/2,1.
At slow .002 and fast .075,
**none** of the 256 tested
programs gives positive margin
at j=128 or 256. Yet both are
below the critical J for some
randomized bit to work. At j=128
the tested p=1/1024 succeeds
outside the four-value grid.
At j=256 even that opening is
too frequent. As a deduction
after the tests take p=1/2048.
Direct rational substitution gives

    h(K(.75(1−p))) < .036917 < .036936 < (1−6p)/(27−12p).

Thus some smaller opening rate
still works. A fresh coin with
p=1/2048 can be implemented by
testing for eleven independent
heads. The bit count excludes
the gate, the source of random
choices, parity measurement and
output logic. A clock or stored
random sequence may add state.

## Verification

The [driver](bursts.py) uses the
effective rate, reconstructs the
four conditional probabilities and
checks direct flow balance. The
[checker](check.py) computes fresh
weights from s,q and solves four
integer balance equations directly.
To check the rare rate it solves
for the derivative of the true-bit
probabilities at p=0. If the
derivative of a−2b is R then
663 gives R=(1−27h)/(6+13h).
The variation in h contributes
nothing at p=0 because the margin
has an overall factor of p.
Inverting this formula recovers
the rare rate independently.

For startup the driver propagates
the four true-bit probabilities
exactly for 128 queries. The
checker uses all eight joint states
through 256. Couple stationary
and blank programs using the same
environment and coins. They agree
forever after one odd. After n
queries any difference in expected
accuracy is bounded by .6ⁿ.
For the 4,096-query sum the
driver uses stationary rewards
thereafter with total error at
most .6¹²⁸/.4. The checker uses
4096·.6²⁵⁶. Both endpoints gave
the same downward rounding in
every case.

All [168 gains](tests.csv) and
[56 limits](controls.csv) passed
the two calculations, including
14,336 finite program checks.
Startup means are in 10⁻¹⁵ units.
The [plan](PLAN.md) predictions
held. The proof over continuous
parameters is a separate algebraic
argument without formal verification.

    python run.py 670
    python -B experiments/670-bursts/check.py --details

[Topic guide](../../FORGETTING.md) · [Sources and methods](../../SOURCES.md#study-670)
