# 664 · Can you tell how often the law flips?

**Eight parity bits give only 52.62%
accuracy. A simple counter gets
94.09% from 1,024 bits.** Both
figures concern identifying a slow
or fast rate kept fixed throughout
the record. They measure a
different task from identifying
the current law or predicting a
fresh label.

There is a cost to the longer
memory. If the rate changes halfway
through the counter's record, the
same summary has exactly the same
distribution for both directions
of change. It gives **no clue**
which rate applies now.

## Where the information lives

Use [650](../650-evidence/)'s
two laws. Start equally likely in
A or B. Before each pair flip the
law independently with probability
H, either .002 (slow) or .20
(fast). Use equally likely rates.
The reader sees comparisons d=s−q,
or only x=+1 when d is even and
−1 when odd. No previous labels
or flip times are given.

Write σ=+1 in A and −1 in B.
Because even has probability
3/5 in A and 2/5 in B,

    xₜ = σₜ εₜ,
    P(εₜ=+1) = 3/5,   E εₜ = .2.

The ε are independent of each
other and of all law transitions.
The individual x are balanced
under either rate. Their **agreement
over time** changes. For j>0,

    E[xₜ xₜ₊ⱼ] = .04 (1−2H)ʲ.

Each independent flip contributes
one factor 1−2H. For varying rates
replace the power by the product
over the intervening transitions.
Even adjacent pairs agree only
51.992% vs 51.2% of the time.

## Best possible short decisions

Compute both likelihoods for every
record. At each step mix the two
current law probabilities with H,
then multiply each by its emission
probability. Sum the final weights.
Pick the larger likelihood, giving
ties half credit. Its accuracy is
half the sum over records of the
larger probability. The full d
likelihood needs only |d| because
its sign, given a nonzero magnitude,
is a fair coin under both laws.

| Magnitude | 0 | 1 | 2 | 3 |
| --- | ---: | ---: | ---: | ---: |
| A, units of 1/120 | 38 | 46 | 34 | 2 |
| B, units of 1/120 | 32 | 64 | 16 | 8 |

These are optimal percentages,
rounded to two decimals. The last
two columns also give the reader
the law just **before** the first
tested flip. A dash means we did
not enumerate that alphabet.

| n | Parity | Full d | Parity with prior law | Full d with prior law |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 50.00 | 50.00 | 51.98 | 51.98 |
| 2 | 50.40 | 50.40 | 53.16 | 53.55 |
| 4 | 50.99 | 51.30 | 55.58 | 56.53 |
| 8 | 52.62 | 53.52 | 59.17 | 60.88 |
| 16 | 55.76 | — | 63.79 | — |

The revealed-law result bounds
any reader drawing on a common
past before a possible change.
Give it the test start and the
preceding law. Given that law, the
earlier record is independent of
the new rate and observations.
This comparison assumes identical
past distributions and equal test
priors. If the new rate is forced
to be the opposite of the old one
and the reader knows this, the
past would carry extra information.

Raw X,Y give no more than d when
Y is fresh and independent, since
X=Y−d. Identical clocks give no
evidence either. A timing cue,
a reset announcing a change, or
a level distribution tied to the
rate would alter the problem. If
both hypotheses give the same
law path, observations conditional
on that path have identical laws.
This includes matching constant
law paths. The *probability* of
such a path still depends on H.

## A bound beyond enumeration

For any observation y with masses
p,q under A,B, set f=(p−q)/(p+q).
Use the equal mixture as a reference
and write w=E₀[f²]. The conditional
likelihood ratio for y is 1+σ f,
and E₀[f]=0. With two samples and
no previous law, the likelihood
relative to independent mixture
draws is

    L_H = 1 + (1−2H) f₁ f₂.

The sign of f is exactly the parity
sign, so the best two-sample decision
needs only parity. This explains
the equality at n=2. At longer
lengths the magnitudes also help.

Use two independent law chains
at rates g,h. When the previous
law is revealed, start them with
the same revealed sign. Averaging
the product of likelihood ratios
for one observation gives
1+w σ σ′. The product of signs
has one-step correlation factor
c=(1−2g)(1−2h). Start total mass
M=1 and signed mass Z=0, or Z=1
with the previous law revealed.
Advance simultaneously n times

    M′ = M + w c Z
    Z′ = w M + c Z.

The final M is E₀[L_g L_h].
With S,F denoting the two rates,
let J=M_SS+M_FF−2 M_SF.
By Cauchy–Schwarz the optimal
probability of naming the rate is

    .5 + E₀|L_S−L_F|/4 ≤ .5 + √J/4.

For 32 parity samples without a
prior law the result is at most
70.881%, and with the prior law
at most 85.494%. By n=64 the
bound is vacuous. This does not
imply perfect recognition. All
finite records are possible under
both rates.

## A counter using disjoint blocks

For each block of 64, set one bit
when the parity sum has magnitude
at least 12. Use the last m bits.
Guess slow when their fraction
exceeds 3/8, fast below, and use
a fair coin on ties.

A block bit is unchanged when
every sign in it reverses. Divide
the signs by the first hidden law
sign in the block. The bit then
uses only the independent ε and
the flips **within** the block.
This proves independence between
disjoint blocks given a fixed
rate schedule. It also exposes a
blind spot. Changing only the flips
across block boundaries is invisible.

Track the even count and law
through a block to get the exact
bit probability, about .56231
under slow vs .19286 under fast.
At a constant rate the bit count
has a binomial distribution. We
also score the best likelihood
decision on the same bits and the
best on disjoint adjacent-pair
agreement bits. Neither is an
optimum over the original records.

| Samples | Fixed rule | Best on block bits | Best on adjacent agreements |
| ---: | ---: | ---: | ---: |
| 64 | 68.47% | 68.47% | 51.80% |
| 128 | 73.00% | 73.00% | 52.52% |
| 256 | 80.24% | 80.24% | 53.57% |
| 512 | 86.19% | 86.75% | 55.04% |
| 1,024 | 94.09% | 94.51% | 57.12% |

At 1,024 samples the fixed rule
mistakes slow for fast 7.19% of
the time and fast for slow 4.62%.
This gives an achievable lower
bound on the best accuracy using
the whole parity record. Repeating
the block rule ever longer under
a constant rate makes both errors
tend to zero by the law of large
numbers. A sliding implementation
needs block timing, an accumulator,
the last m bits and a count.

## Reversal and a possible pointer input

Change rates silently in the last
32k observations. Combine the bits'
individual probabilities, including
one split block for odd k. For
m=16, the chance the fixed rule
calls the rate slow is

| Samples since change | Slow to fast | Fast to slow |
| ---: | ---: | ---: |
| 0 | 92.81% | 4.62% |
| 256 | 78.14% | 20.32% |
| 512 | 50.36% | 50.36% |
| 768 | 20.32% | 78.14% |
| 1,024 | 4.62% | 92.81% |

Reversing the order of whole
blocks leaves the count law
unchanged. Within a block the
absolute sum also has the same
distribution under exact reversal
of the 63 internal flip rates.
But applying the new rate before
observation 33 puts 31 old and
32 new transitions inside that
block. For m=1 at the half window,
the slow calls are 30.89% and
31.59%, as opposed to equality.

An alternative input for a physical
device is the squared value of the
[654](../654-pointer/) arithmetic
pointer u. Take a=.95, b=.05,
μ=.2, ρ=1−2H. With u′=a u+b x,
track z=E[uσ] and v=E[u²].
The incoming parity has conditional
mean μ times the incoming law sign,
so E[u x]=μρ z. This gives

    z′ = aρ z + bμ
    v′ = a² v + 2ab μρ z + b².

Under a fixed rate the stationary
expected square is

    b/(1+a) · [1+2μ² aρ/(1−aρ)].

It is .06172 for slow and .02836
for fast. After 32 new samples,
starting at the old stationary law,
the means are .02982 slow to fast
and .05111 fast to slow. Both
have passed the midpoint. However,
a single square fluctuates. Even
the best decision from **all** new
parities plus the previous law
has the 85.494% upper bound above
after 32 samples with a common
past. A fast change in expectation
cannot establish accurate decisions
on individual paths. Averaging
the square over time would smooth
it at a cost in responsiveness.

## Independent checks

All [planned](PLAN.md) predictions
passed. The [driver](volatility.py)
expands prefixes and uses the
two-mass bound. The [checker](check.py)
works backward from suffixes,
derives emissions from q and s,
and uses four joint states in the
second moment. For the block test
it tracks the running sum relative
to the current law sign, and
for the pointer it uses the closed
form of the two geometric decays.
All [32 short tests](tests.csv)
and [67 controls](controls.csv)
agreed exactly. Table probabilities
and moments use 10⁻¹² units rounded
down except upper bounds rounded
up. No trajectories were sampled.

    python run.py 664
    python -B experiments/664-volatility/check.py --details

[Topic guide](../../FORGETTING.md) · [Sources and methods](../../SOURCES.md#study-664)
