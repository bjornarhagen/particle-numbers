# 394 · Can two blind readings give away the sign?

**Yes. Each reading by itself gives a fair
coin. Together they can tell +1 turn from
−1 with 75% accuracy.** The trick is to
take both readings before the angle error
changes. A fresh error spanning one full
turn on every reading would leave us at
50% forever.

## Try two readings

Compare a wave with a rotated copy as in
[384](../384-rotate/). Keep the center exact.
The rotation is off by an unknown angle
uniform over a full turn. For now suppose
that angle stays fixed for two readings
and there are no other angle errors.

1. Set the rotation and reference phase
   both to zero. Record the answer, + or −.
2. Add a quarter turn to both settings
   and record the second answer.
3. Guess +1 if the answers agree and
   −1 if they differ.

For +1 the two changes cancel in the
comparison. For −1 they add up to a half
turn. So if the unknown angle makes the
average first answer c, the second average
is c or −c. Each individual average goes
to zero when we average over the angle.
The product has average +1/2 or −1/2,
since the average squared cosine is 1/2.
That gives agreement chances of 3/4 and
1/4. The [proof](PLAN.md#a-single-pair)
shows the rule is optimal, even allowing
the first answer to guide the second look.

If there is also fresh independent jitter
at each reading, write a for the [contrast
it leaves](../391-jitter/). This scales
both averages by a, after a possible phase
shift. The product scales by a². The best
success becomes 1/2+a²/4. If a=0, even
the pair loses the sign. With a new shared
angle every two readings, majority vote
on the pairs with a fair tie is optimal.
An unpaired last answer adds nothing.

## How much can longer batches help?

In the [finite test](pairs.csv) we kept
the angle fixed across all b readings.
Suppose a setting adds phases α and β in
the two possible comparisons. If x is
rotation and t reference, choose x−t=α
and x+t=β. Each phase can be any of four
quarter-turn marks. This gives sixteen
settings. Here are the best chances when
a=1. Feedback means that earlier answers
can guide later settings.

| Readings | Fresh angle per pair | One angle, fixed settings | One angle, feedback |
| ---: | ---: | ---: | ---: |
| 2 | 3/4 | 3/4 | 3/4 |
| 3 | 3/4 | 3/4 | 3/4 |
| 4 | 3/4 | 25/32 | 27/32 |
| 5 | 3/4 | 27/32 | 15/16 |
| 8 | 27/32 | 15/16 | 7953/8192 |

All three contrasts tested, 1, 1/2 and
1/4, showed a feedback gain at four looks.
For all three, eight looks with fixed
settings and one shared angle beat four
independent pairs.

## After scoring, why did the third look add nothing?

**It was the four-direction restriction.**
Allow any phases. With three looks and
a=1 we can achieve **25/32** with fixed
settings and about **85.36%** with feedback.
Here is a separate deduction after seeing
the table. It uses no further measurements.

For fixed settings try three identical
phases for +1 and phases 0°,120°,240°
for −1. Guess +1 if all answers agree,
otherwise −1. With a=1 all agree with
probability 5/8 for +1 and 1/16 for −1.
The average success is 25/32. To make
both signs equally easy, toss a fair coin
in advance to decide whether to exchange
the roles of the signs in both the settings
and the decision.

### Best possible with three looks

Represent the chosen phases by unit vectors
u_i for +1 and v_i for −1 in the plane.
On any answer path s₁,s₂,s₃ these vectors
are fixed, even with feedback. Write

    D_ij = u_i·u_j − v_i·v_j,       ρ=a²/2,
    S = D_12 s₁s₂ + D_13 s₁s₃ + D_23 s₂s₃.

The probability of that path under +1 is
[1+ρ Σ_{i<j} s_i s_j u_i·u_j]/8. Expand
the three conditional probabilities and
average over the shared angle. The single
and triple terms vanish by a half-turn
shift. Pairs give the dot products as in
the two-look rule. For −1 use v instead.
Thus the difference is ρ S/8. Summing the
larger probability at every leaf and
dividing by two gives optimal equal-prior
success

    1/2 + (ρ/4) E |S|,

where this expectation weights all eight
paths equally. As above an independent
label swap achieves the same score on
the worse sign.

For fixed settings let A≥B≥C be the
three absolute differences |D_ij| sorted.
E |S| is the average absolute signed sum
of A,B,C over all sign choices. The three
pair signs multiply to one, and reversing
all three supplies the other choices with
no change to |S|. Averaging A+B+C,
A+B−C, A−B+C and |A−B−C| gives
max(A,(A+B+C)/2).

Now A≤2 and A+B+C≤9/2. Indeed choose
signs making every D_ij nonnegative after
multiplication. Up to overall reversal
these signs are pair products of three
signs, so they can be absorbed by reversing
individual vectors in both lists. The sum
of the three pairwise dot products within
either list lies between −3/2 and 3, since
twice this sum is the squared length of
the vector sum minus three. The difference
is at most 9/2. The example above attains
the bound, giving **1/2+9a²/32**.

For feedback fix the first answer. Let
c=u₁·u₂ and d=v₁·v₂. Write s=s₁s₂.
Averaging |S| over the last answer gives
the larger of |c−d| and

    |(u₁+s u₂)·u₃ − (v₁+s v₂)·v₃|.

Align u₃ with its sum and v₃ opposite
its sum to maximize the second quantity
at √(2+2sc)+√(2+2sd). Either direction
works for a zero sum. This maximum also
covers |c−d| since √(2y)≥y on [0,2].
Averaging over the two values of s gives
at most 2√2 by concavity, attained with
c=d=0. Thus **1/2+a²/(2√2)** is optimal.
For example start both phase lists at
0° then 90°. On agreement use 45° and
225° for the third look. On disagreement
use −45° and 135°. These choices explain
why restricting the phases to quarter
turns cost information.

## When the magnitude is unknown too

Keep an offset for B looks, with a final
batch allowed to end early. Ask for error at
most ε≤1/4 on every integer from −M to M.
For B≥2 and positive contrasts, sort the
fresh-error contrasts for the M positive
counts from weakest to strongest as a_(k).
The cost in readings lies between Q_B/44
and ⌈2²⁰ Q_B⌉ where

    Q_B = max over k of log(k/ε) / [a_(k)² min(1,B a_(k)²)].

The [proof](PLAN.md) also covers arbitrary
unknown shared angles fixed in advance,
with success required for every sequence.
It allows exact nominal settings, arbitrary
processing and independent random choices.
The constants leave room for improvement.

With no fresh jitter even pairs suffice
for cost of order log(M/ε). For fresh
uniform errors of golden full width
(3−√5)/2 turns, at fixed accuracy the
cost grows like M⁸ with pairs. A shared
angle lasting order M⁴ looks brings the
cost down to order M⁴. These are growth
rates up to constant factors.

### The missed forecast

At the golden width let H be the inverse
square of the weakest contrast and K=⌈H⌉.
With ε=exp(−4) and M≥8 we get

    Q_B = 4H max(1,H/B).

The last drop to Q=4H is from K−1 to K.
We predicted that rounding both Q values
up would hide the drop at least once.
It stayed visible in all thirteen tested
Fibonacci ranges. Write H=K−1+f with
0<f≤1. The drop is 4f+4f²/(K−1).
Every [stored ceiling of Q](blocks.csv)
exceeds 4(K−1)+1, so f>1/4 and the drop
exceeds one every time. At M=610 the
rounded values came closest, falling from
404,016,475,607 to 404,016,475,606.
These are difficulty measures. A change
in the exact optimal budget remains open.

## Reproduce

From the project root run `python run.py 394`
or independently check the saved tables
with `python -B experiments/394-shared/check.py --details`.
Both use standard Python. The two methods
agreed on all 24 sign comparisons and 208
budget rows. The rounded tie was the only
forecast miss.
