# 477 · Can a long wait buy a fixed brightness tolerance?

[474](../474-aliases/) requires some long waits when
the normalized brightness error has a positive floor
and no upper count is supplied. Try to meet this limit
on a pure launch. At carefully spaced times, an integer
number of turns would leave no signal in the leading
cosine. The small frequency correction could then reveal
the size of the count.

## What the reader gets

Keep [452's pure launch, wave and push](../452-native/).
Take any integer n≥10⁶, with no upper bound. Read
J=exp(t/2)|u(t,x)|² at one fixed site at increasing
times. Each reading can have independent absolute error
up to **.001**. Assume exact times and processing, with
no errors in the wave or its preparation. Predict

* every count recovered without replay,
* last observation at a time between .20n and .53n,
* at most 2⌈log₂ n⌉ observations.

These are bounds on the model with normalized readings.
The corresponding raw brightness tolerance becomes
exponentially small. We do not claim the rule works
for an unknown phase ripple or inaccurate clock.

## What accumulates

Use (1) of [474](../474-aliases/PLAN.md#a-pure-launch-nearly-repeats),
k=n/R, R=5/2, λ=√(k²−17/16).
The transformed real field amplitude y satisfies
|y−cos(λt)|<3.01/λ and |y|≤1.001 at all times.
Since λ>n/3, we have

    |J−cos²(λt)| < 19/n                                    (1)

uniformly, no matter how long we wait. In units of πR,
the model phase is π(n−z) per unit, with

    z=n−√(n²−425/64)=(425/64)/(n+√(n²−425/64)).

Thus 3.3/n<z<3.4/n. A reported J differs from the
model brightness by less than .0011. Twice the reading
minus one differs from cos(2λt) by less than .003.

## First find the size

Take readings at times πR times 1,2,4,8,… . Stop this
stage at the first q=2ᵖ with reported J below .9.
At these times the model is exactly cos²(πqz).
If qz≤.09, even the lowest legal report exceeds .9.
For .11≤qz≤.22 even the highest report is below .9.
Use the cubic lower bound on sin(.11π). Thus we stop
by the first doubling past .11 and

    .09<qz<.22,        15q<n<38q=N,         p≥15.

Remember X=twice this last reading minus one and
Y=√(1−X²). Put β=2πqz, unknown to the reader.
Since .56<β<1.39, both X and cos β lie between
zero and .86. Therefore |X−cos β|<.003 and
|Y−sin β|<.006 by the derivative of √(1−X²).

## Then recover one binary digit per reading

Let L=p+6, so 2ᴸ>N. Start with r=0. At step j=1,…,L
we have r=n modulo 2^(j−1). Put

    a=2πr/2ʲ,
    U=X cos a+Y sin a,       V=X sin a−Y cos a.

These estimate cos(a−β) and sin(a−β), each to within
.009. Use the following time and sign reference.

| Condition | Time divided by πR | Reference |
| --- | --- | --- |
| abs(U)≥.2 | q+j+2⁻ʲ | U |
| abs(U)<.2 | q+j+2⁻ʲ+1/(4N) | −V |

Compare the sign of twice the new reading minus one
to the reference sign. If they differ add 2^(j−1)
to r. At the end give r.

To justify the comparison write the actual next bit
as b∈{0,1}. Without the optional shift the model angle
2λt is, modulo 2π,

    a+πb−β−2πz(j+2⁻ʲ).

The integer j keeps times increasing. Its extra
frequency drift, including the 2⁻ʲ term, is below
.0011 since

    (L+1)/n < (p+7)/(15·2ᵖ) ≤ 22/(15·2¹⁵).

In the first case twice the new reading minus one is
therefore within .014 of (−1)ᵇU. In the second the
phase advances further by δ=π(n−z)/(2N), where
.61<δ<π/2. The reported contrast is within .023 of

    (−1)ᵇ(U cos δ−V sin δ).

Since U²+V²=1, now |V|>.97. Also sin δ>.56.
The expression in parentheses has the sign of −V and
magnitude above .97·.56−.2. Both comparisons are safe,
and the new r is the correct residue modulo 2ʲ.

## Costs and limits

All times increase, since j+2⁻ʲ increases by at least
.75 and the optional shift is smaller. The last time
is above πRq>.20n and below πR(q+L+1)<.53n. We took
2p+7 readings, and ⌈log₂ n⌉≥p+4.

The linear order of the waiting time is necessary at
this normalized precision by [474](../474-aliases/)
on exact replies, even with arbitrary times and whole
pictures. For exact counts the same argument applies
at **every** n since any larger count is a different
answer. The logarithmic number of readings is also
necessary in the worst case. On pure launches the
energy estimate in 452 gives 0≤J≤1.001. Round to
the nearest of 501 multiples of .002 from zero to
one. These constant reports are legal and give at
most 501ˢ terminal paths with at most s pictures.
For the inputs from 10⁶ through M correct recovery
requires 501ˢ≥M−10⁶+1.

The corresponding tolerance in the raw squared length
is .001 exp(−t/2) when the reading is normalized by
the reader. At the last observation this is below
.001 exp(−.1n). This is the expense of this particular
rule. The fixed raw accuracy obstruction in 474 still
applies.

## Checks before scoring

Take n in order

    10⁶, 1346269, 1740803, 1740807, 2178309, 63245986,
    10⁹, 10¹², 2⁴⁰−1

and then s=−1,0,1. At observation i starting with i=0
use synthetic J reports cos²(λt)+(−1)ⁱ·s·.0009.
They fit the true wave by (1). Save 27 rows in
`tests.csv`.

    n,s,p,reads,shifted,time,bits,call

Give the strobe exponent, number of readings, number
of uses of the shifted branch, last time rounded down
in units of 10⁻⁶, least b with 2⁻ᵇ≤.001 exp(−t/2)
at that last time, and recovered count. Predict the
same p at each stress for the given n, respectively

    15,16,16,16,17,21,25,35,35.

Predict every call correct, all cost bounds above,
.14n<bits<.39n and at least one shifted reading
for n=1740803 and 1740807.

### Why shift?

For p=16,…,24 take q=2ᵖ, n=425·2^(p−4)+3 and m=n+4.
The two counts share the first two bits. Try **common**
reports cos²(πr/(8q)) at each doubling r=1,2,…,q
with r a power of two, then cos²[π(n/2ʲ−1/8)]
at j=1,2,3 if using the unshifted times throughout.
These last values equal the corresponding ones for m,
including exactly 1/2 at the third bit. Check stop
at q and that the rule would actually use the first
two unshifted times and shift the third. Here N=38q.

For a=n,m let zₐ be its correction. The common
reports at unshifted times fit the true waves to within

    cost=maxₐ [π(|qzₐ−1/8|+3.125zₐ)+19/a].

Use (1) and the derivative bound one of cos². At the
shifted third time compare the two model brightnesses.
In `controls.csv` give nine rows in order

    p,n,m,cost,gap

Round cost up and the absolute model gap down in units
of 10⁻¹². Predict cost below .00004 and true gap
between .88 and .90, including 19/n+19/m on either
side of the model gap. This only tests the need to
handle small contrast in this particular bit reader.

Use independent standard Python calculations. The driver
uses Machin's formula, integer roots, direct phase
reduction, Taylor series, X,Y rotations and logarithms
via the inverse hyperbolic tangent series. The checker
uses the arctangents of 1/2 and 1/3, root bisection,
the rationalized z, angle addition and doubling, and
logarithms from the series for −log(1−x). Check each
residue and exact time order, all rounding and decisions
with rational enclosures. Keep misses. Leave insufficient
precision or disagreement open. Verify every row by
default with extra reporting under `--details`.
