# 661 · Reading after the pointer writes

**The immediate undo is dispensable
if the order of events changes.**
With a 2% chance of a switch per
comparison, the later read beats
the best memoryless decision. At
10% it loses. This holds for the
ideal impulsive apparatus, including
the reaction on the pointer.

These are bounds on accuracy for
one fresh prediction after n earlier
pairs. They include all possible
histories with their probabilities.
No claim applies to every history
or either law alone.

## What changes between schedules?

Use [650](../650-evidence/)'s laws
A and B, equally likely. The fresh
comparison d=Y−X=s−q combines an
unknown change s and noise q. Draw
pairs independently given their
laws. Y is uniform on the eight
launch levels and independent of
the law, s and q. After each pair
flip the law with probability H
independently of earlier choices.
No labels or switch times reach the
instrument. Without history the
best accuracy is 7/12.

The pointer tracks how often d
is even. Even values are more
frequent under A. Its old inputs
lose 5% of their weight at each
step. When switches are frequent,
the old law can still dominate
the pointer after it stops helping
with the next decision.

At h=1/64 let S=.01h=1/6400,
Ω=√2, P=2π/Ω and a=.95. Releases
are P apart. Use a fresh receiver
C on every pair and keep a common
pointer. The difference between the
two schedules is when the receiver
and pointer interact.

| Schedule | At release | After P/4 | After P/2 |
| --- | --- | --- | --- |
| Immediate, [654](../654-pointer/) | Read and undo | Write | — |
| Delayed, [657](../657-feedback/) mode 2 | — | Write | Read and keep reaction |

Both perform this pointer update

    r_new = a r + (1−a) cos(π W),
    W = (1−C)/(ΩS) at the write.

In the immediate schedule r is
the pointer position M at release.
The raw D is −C′/(2S) at release.
Read D+7/16+r/2 with cuts ±.5.

In the delayed schedule r is
−√a M at the preceding read.
The raw D is +C′/(2S) just before
the later read impulse, because
the velocity nearly reverses over
half a period. Read D+7/16+r_new/2.
This uses the current d in the
write before predicting. Both
schedules get exactly the same
wave through the instant of writing.

With ideal D=W=d, the immediate
answer changes at r=1/8. The
delayed answers change at

    d=−1   r=(.125+.05)/.95 ≈ .18421
    d= 0   r=(.125−.05)/.95 ≈ .07895.

No other d can change answer.
Treat exact ties as misses. We
must track the two decision
thresholds separately. Treating
the new pointer as independent
of the current input would give
the wrong probabilities.

## Accuracy bounds

The following percentages are rounded
**outward**. The signal bounds in
budget 3 apply to both schedules
at the stated contact width. Budget
4 adds an arbitrary error up to .01
to the final observed score. It
does not change the momentum or
future state.

| H | n | Delayed | Immediate | Delayed with ±.01 | Immediate with ±.01 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 128 | 63.217–63.671 | 63.466–63.917 | 62.178–64.636 | 62.474–64.837 |
| 0 | 256 | 63.289–63.612 | 63.540–63.858 | 62.255–64.580 | 62.553–64.780 |
| 2% | 128 | 60.082–60.640 | 60.222–60.790 | 58.821–61.844 | 58.991–61.966 |
| 2% | 256 | 60.163–60.560 | 60.306–60.708 | 58.905–61.766 | 59.078–61.884 |
| 10% | 128 | 57.392–58.042 | 57.432–58.103 | 55.935–59.454 | 55.986–59.502 |
| 10% | 256 | 57.487–57.949 | 57.530–58.004 | 56.033–59.362 | 56.088–59.405 |
| 50% | 128 | 56.152–56.846 | 56.140–56.861 | 54.600–58.357 | 54.589–58.367 |
| 50% | 256 | 56.253–56.747 | 56.245–56.755 | 54.705–58.259 | 54.699–58.263 |

* At 2% both still beat 58⅓%
  with the added error. At 10%
  the stressed bounds straddle
  58⅓%. Without the added error,
  both schedules lose at 10%.
* At 50% the stressed upper bound
  crosses below 58⅓% when using
  256 earlier observations. The
  longer window reduces uncertainty
  about the initial pointer. It
  does not change the mechanism.
* The physical accuracy intervals
  overlap. This does not rank the
  schedules. For **ideal arithmetic**
  without switches and n=256, a
  small difference is established.
  The immediate lower bound 63.63795%
  exceeds the delayed upper 63.51075%.
* Even using [657](../657-feedback/)'s
  wider raw error bound .003, the
  delayed upper bound at 10% and
  n=128 is **58.32902%**, narrowly
  below 58⅓%. With .01 additional
  error and 2% switching its lower
  bound is 58.56898%. All planned
  predictions passed. See the
  [delayed](tests.csv) and
  [immediate](controls.csv) tables
  for every budget.

## Sharpening the delayed read bound

Use all 56 launches of
[659](../659-enclosure/), with
Y=4.31,…,11.31 by ones and
d=−3,…,3. At the preceding read
assume |r|≤1. For the delayed
schedule also require

    |b|≤3·10⁻⁶,    b=M′+λM,    λ=−log(a)/P.

Both conditions hold from a blank
start and persist by 657. The b
bound matters because b affects
receiver velocity at the write.

For every pair 659 certifies
|D−d|<.000651 at immediate read
and |W−d|<.001028 for both
schedules. The immediate read is
exactly undone. The delayed write
kick on C′ has magnitude at most
6.9·10⁻⁶ by 657. Its global bound
|D−d|<.003 suffices to exclude
all changes of answer except at
d=−1,0. Even with .01 extra
score error the shift from d is
between −.0755 and .9505.

Here is a tighter estimate for
those two d. During preparation
V=C′+i(C²−1)/Ω rotates at rate
ΩC with real drive −2CI from
the linked source intensity I.
By 657 we have |C−1|<.0062 and
|I′|≤.5 in each contact. In the
integral for V at release, pair
times u and T+u with 0≤u≤h and
T=P/2. Their remaining angles obey

    |θ₁−θ₂−π| ≤ π·.0062,    |θ₂| < .0223.

Thus |sin θ₁+sin θ₂|≤π·.0062.
Here X≤12.31 so I₁<.131 and
I₂<.121. Launch intensities
differ by at most .01, giving
|I₁−I₂|≤.01+h=.025625. Split
the imaginary integrand apart
from the factor −2 into

    C₁I₁(sin θ₁+sin θ₂) + (C₂I₂−C₁I₁) sin θ₂.

Integration yields

    |Im V| ≤ 2h [1.0062·.131·π·.0062
           + (1.0062·.025625+.0124·.121)·.0223]
           < .0001.

Release speed is at most
2S(1+.000651)<.000313. Free
flight preserves |V| and the
write can add at most 6.9·10⁻⁶.
Thus |V|<.000336 through the
instant before reading, giving
|C−1|<.00024. The phase errors
over the half period and final
quarter are below .00076 and
.00038. In the real component the
initial speed enters with cosine
near −1, the imaginary part with
sine near zero, and the write kick
with cosine near zero. Thus

    |D−d| ≤ .000651 + [.000313·.00076²/2
              + .0001·.00076 + .0000069·.00038]/(2S)
           < .001.

This sharper bound restricts the
current d only. Earlier inputs
may include any d on the grid.

## Counting every history

Use [655](../655-window/)'s
auxiliary grid with spacing 1/Q,
Q=8000. Start a copy z at zero
even when r is unknown. At each
history step round a z+.05(−1)ᵈ
to the nearest grid point, half
ties away from zero. If |W−d|≤f,
then |cos(πW)−(−1)ᵈ|≤π²f²/2≤5f².
Starting with error ≤1, multiply
it by a at each step and add at
most 1/(2Q)+.05·5f². After n steps

    |r−z| ≤ R = aⁿ+(1−aⁿ)(10/Q+5f²).

Use f=.002 throughout except in
ideal arithmetic, where f=0.
Let e bound the raw error plus
any final observation error on
d=−1,0. Budgets 0 through 4 use
e=0,.003,.013,.001,.011 in order.

The immediate pointer has center z
and radius R. For the delayed
pointer, apply the fresh update
without another rounding step.

    center = a z + (1−a)(−1)ᵈ
    radius = a R + (1−a)5f².

For each of d=−1,0 use

    center + radius + 2e < 1/8      low
    center − radius − 2e > 1/8      high
    otherwise                       uncertain.

Draw s uniformly from −1,0,1
independently of q. The weights
of q=−2,…,2 out of 40 in A and B
are (1,16,6,16,1) and (4,4,24,4,4).
For either law, the fixed answers
outside d=−1,0 get 40 of the 120
fresh cases right by weight.
For each vulnerable d separately,
the low answer is d and the high
answer is d+1. Add the following
weights to the fixed successes.

| Law | Low | High | Uncertain |
| --- | ---: | ---: | ---: |
| A | 6 | 16 | 0–22 |
| B | 24 | 4 | 0–28 |

The uncertain strip allows all
misses or every possible success.
This is safe even if the error
depends on the underlying input.

The probability of even d is 3/5
in A and 2/5 in B. For each law
move the grid masses with those
weights, then mix the two laws
with the stated switch chance.
Equal priors stay equal, so the
result in each law is conditional
on that law at the next step.
This yields integer counts with
denominator den=500ⁿ. Each low
or high column sums the two
corresponding masses, one per
vulnerable d. Divide the last
two columns by 240·den for
accuracy. A window can start
later in the same process since
the pointer bounds persist and
the law stays balanced.

## Verification and costs

The [driver](delayed.py) uses
mirror symmetry between laws and
cumulative counts at rational
cuts. The [checker](check.py)
propagates both laws explicitly
by listing the parents of each
grid point. It checks symmetry,
normalization and the error
recurrence, searches the cuts
and enumerates fresh outcomes
from s and q. All 80 rows agreed
exactly. Neither computation
imports saved wave measurements.

    python run.py 661
    python -B experiments/661-delayed/check.py --details

The delayed schedule saves an
inverse kick but waits P/2 to
read. The next pair starts at
P/2−h, so this requires two
isolated receiver channels at
the stated throughput. See
[657](../657-feedback/) for
work, heat and timing sensitivity.
The apparatus still supplies
exact timing, preparation, a
cosine interaction, a fixed
threshold and a passive read.
The bounds cover these equations
and this grid. Finite actuators,
clock error and sensor loading
remain open.

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-661)
