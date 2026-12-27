# 474 · Can a finite list of pictures always tell us the label?

The early readings in [471](../471-early/) use an upper
count. Remove that information. Allow the reader to see
the **entire ring** at each exact time, to pick the next
time from all previous replies, and even to replay the
launch. Can we always decide Fibonacci membership or
primality?

## Model and predictions

Use the [pure launch of 452](../452-native/PLAN.md) with
R=5/2 and arbitrary integer count n≥10⁶. Its squared
length is constant around the ring at each time. This
subfamily also gives obstructions for larger families
that allow a pure launch. Assume exact processing.

A deterministic reader chooses each finite time t≥0
and a positive error allowance η **before** the reply.
The reply can be any picture within η everywhere of
J=exp(t/2)|u(t,x)|². Errors can act together and need
not average out. One query gives one time. A reader
must halt with the correct answer for every allowed
record of readings on every actual input.

* With a fixed positive lower bound on the allowances,
  bounded times cannot suffice. This holds even when
  the finite number of pictures can depend on the
  input. For raw brightness with a fixed positive
  allowance floor the obstruction covers **all times**.
* With a common finite cap on pictures, even removing
  both the time bound and the allowance floor cannot
  suffice. Each individual allowance must remain positive.
* With clock error alone and exact brightness, either
  a common positive floor on time allowances or a
  common finite cap on pictures has the same obstruction.
* If the number of queries is finite on each actual
  record with **no common cap**, shrinking brightness
  errors and an exact clock can decide Fibonacci
  membership by repeated observations at one time.

The negative statements concern each label separately.
They also exclude full count recovery. We make no claim
about monitoring a whole time interval, observing field
directions or receiving exact brightness at exact times.

## A pure launch nearly repeats

Put k=n/R, λ=√(k²−17/16). In [452](../452-native/PLAN.md#a-single-oscillator)
the amplitude y after removing damping satisfies

    y″+λ²y=−exp(−t/2)y³,      y(0)=1,   y′(0)=−1,   J=y².

The decreasing energy there gives |y|≤1.001 for all
t≥0. Integrating against sin(λ(t−s))/λ gives

    |y−cos(λt)|≤(1+2·1.001³)/λ < 3.01/λ.                     (1)

Integrating instead at k with force (17/16−exp(−t/2)y²)y
gives |y−cos(kt)|≤(1+1.064t)/k. Thus

    |J−cos²(kt)| < 6(1+t)/n.                                 (2)

### A larger count can imitate any finite list

Take any fixed finite times t₁,…,tᵣ. For integers L,Q≥1,
write xᵢ=Ln tᵢ/(πR). Consider the fractional parts of
the vectors jx for j=0,…,Qʳ. Two fall in the same one
of Qʳ equal boxes of side 1/Q. Subtract their indices.
Some 1≤q≤Qʳ has all qxᵢ within 1/Q of integers.

Take

    m₁=n(1+2Lq),      m₂=n(1+3Lq).

The leading brightness cos² at either new count differs
from that at n by less than 3π/Q at every listed time,
since cos² has derivative of magnitude at most one.
Both larger counts are composite. At most one is
Fibonacci, since their ratio is below 3/2 whereas
successive large Fibonacci terms have ratio above 3/2.
Thus from any Fibonacci or prime n we can choose an
outsider for the corresponding test. Taking L and Q
large makes (2) at that outsider and the leading
differences as small as desired **on this finite list**.

### Follow one real record

Follow the reader on the exact replies at a positive
example n until it halts. If every allowance on that
path exceeds 6(1+tᵢ)/n, there is a positive minimum
slack on the finite list. Choose the larger outsider
as above within that slack. The exact replies from n
are legal for the outsider too. Induction gives the
same next query each time, then the same wrong output.
Consequently a correct reader needs **some** query with

    ηᵢ ≤ 6(1+tᵢ)/n.                                         (3)

At a fixed allowance floor η this forces a time at
least ηn/6−1. With raw brightness the right side of
(3) acquires the factor exp(−tᵢ/2), making it below
8/n for all times by maximizing (1+t)exp(−t/2).
Positive examples are unbounded for either label.
For primes use the elementary product-plus-one argument.

### Why the cap on steps changes matters

Suppose instead we have a finite cap on the number
of pictures. Begin with all positive examples for
one label. At each query, partition [0,2] into
finitely many intervals shorter than ηᵢ/3. Retain
an infinite set of candidates whose exact readings
lie in one such interval and reply with its midpoint
everywhere. Each finite prefix still fits infinitely
many actual inputs. Thus the cap forces a decision
after finitely many queries.

Now take a surviving n large enough that (2) is below
ηᵢ/3 at every time on this path. Choose the outsider
so that its distance from the leading picture at n
is also below ηᵢ/3 everywhere on the list. Both
labels admit the same record. The argument also works
for raw brightness, using the corresponding scaled
allowances. Without a common cap the successive infinite
sets might have empty intersection. Termination on actual
inputs would then give no reason to stop on that path.

## What if only the clock has errors?

Each query now has its own positive time allowance,
and the actual time can be any nonnegative time within
that allowance of the request. The reader receives
exact brightness without an independent reading of
the true time. By (1), y alternates signs at successive
nonnegative multiples of π/λ. Every forward time
interval of length 2π/λ<19/n contains a zero.
Thus all-zero replies are possible when every time
allowance on a path is at least 19/n. Zeros work for
raw and normalized brightness alike.

With a common positive time allowance floor choose
large counts of either label before starting. Both
can answer zero at every step. With a common step cap
and no floor, each finite all-zero prefix still fits
arbitrarily large counts of both labels, so this path
must halt. These arguments allow a separate clock
error per picture. A single unknown offset shared
by all the times is a different model.

## A necessary exception

Use an exact clock and the time T=πR(3−√5)/2 from
452. At step s=1,2,… ask for J with error at most
2⁻ˢ. Stop when the entire reported interval of possible
true values lies strictly above or below one. Say
Fibonacci in the first case. [457](../457-nodes/PLAN.md#the-same-gap-at-an-exact-node)
gives the correct sign with |J−1|>.5/k²>3/n² on
the pure launch. Thus the rule always stops by
2⌈log₂ n⌉ without knowing n. It may require replaying
the same instant with finer precision.

An endless sequence of ones never triggers the rule.
Every finite prefix is possible for some large Fibonacci
terms and their doubles by the same near returns as
[452](../452-native/PLAN.md#the-cost-of-a-single-frame).
No **single** actual count can realize the infinite
sequence. This is why a finite record argument must
respect the precise meaning of termination.

## Finite checks

For j=31,…,40 take n=Fⱼ. For each j use M=32,64,128.
Set the allowance on J to 4/M. Query times πR times
these three numbers x, in order,

1. 1/3,
2. α=(3−√5)/2,
3. √b−1, choosing b=2 if the first reply exceeds
   1/2 and b=3 otherwise.

Reply with cos²(πnx) each time. Use the least q≥1
for which d=3q has both dα and d(√b−1) within 1/M
of integers. Put m=n+d. Give 30 rows to `tests.csv`
in the order above.

    j,M,n,b,d,m,first,second,third,gap

Give the three replies and the absolute difference in
the third leading brightness at n and m. Round down
in units of 10⁻¹². Predict

* b=2 exactly for j divisible by four, q≤M², and
  m strictly between Fⱼ and Fⱼ₊₁,
* all replies legal for both counts, including the
  bound (2). Every t is below 8, and 54/n+π/M<4/M.

Try to break each particular ambiguity with two further
times πR/(2d) and πR[1/(2d)+1/(4n)]. Predict that one
true brightness difference exceeds .67. At the first
time the leading difference in magnitude is |cos(πn/d)|.
At the second it is within πd/(4n) of |sin(πn/d)|.
Use max(|cos|,|sin|)≥1/√2, d≤3·128² and (2) twice.
These extra times use the candidate pair.

In `controls.csv` use the same j then a=1,2, taking
count t=aFⱼ and k=t/R. Give 20 rows

    j,a,t,bits,stop,zero,call

Here bits=⌈log₂ t⌉. Use D₂ from [457](../457-nodes/PLAN.md#what-the-camera-sees)
at T and the pure launch. Give stop as the least s≥1
for which

    |D₂|−81000/k > 2k²·2⁻ˢ.

This is a sufficient step for every allowed reply.
Use call=1 above one and −1 below one. Give zero as
the largest s≥1 for which 2⁻ˢ≥2π/λ, the proven
all-zero clock range. Predict 2·bits−5≤stop≤2·bits,
zero equal to bits−5 or bits−4, and call positive
exactly at a=1. Check all bounds before rounding.

Use two standalone standard Python programs. The
driver uses Machin's formula, integer roots, a direct
scan of q, direct phase reduction, Taylor cosine and
exponential series and the square in 457. The checker
uses arctangents of 1/2 and 1/3, root bisection,
exact integer comparisons for both distance conditions,
Fibonacci phase errors, double-angle cosine, reciprocal
exponential and expanded brightness. Check every row
by default with additional reporting under `--details`.
Certify rounding, signs and guards. Keep misses and
leave disagreement or insufficient precision open.
