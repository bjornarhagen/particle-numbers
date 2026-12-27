# 543 · Commit before either distant peak

**Yes, the camera can commit to a start
before seeing either distant reading.**
It needs one pilot at 99% of the planned
wait. A single comparison bounds how much
the remaining 1% and unknown sensor errors
could change the decision. In every allowed
future, the reader recovers the count,
selected start index and wait from two
unchanged heights.

This preserves [539's assumptions](../539-adjacent/):
the full smooth-wave model, n≥10⁷, a known
brightness scale, continuous raw sensor
error at most n^(−3/2), the same starting
window and accurate counting from that
unknown start. Observation from launch
is continuous. Only selected peak heights
and local return numbers enter the decision.
The proof assumes the two numbers sent
arrive unchanged and uses exact arithmetic.

| Feature | 539 | Here |
| --- | --- | --- |
| Wait mⱼ | 663300·3ʲ | Same |
| First switching threshold u₁ | 6020 | 4100 |
| Later thresholds | 6030·3^(j−1)−10 | 4110·3^(j−1)−10 |
| Angular cap at h≥1 | .92 | .925 |
| Last offset needed to choose | m+1 | .99m |
| Distant endpoints inspected | Two | One |

The new switching thresholds can give
three times the old wait on the same
measurements. The proof still ensures
completion by time 4.5. The extra pilot
is itself a late measurement. The result
does not imply the camera can decide from
just the first two peaks.

## Camera and reader

Follow [the plan](PLAN.md). Write R=5/2,
k=n/R, T=πR/2, F=exp(−T/2), xᵢ=−2 log(bᵢ/F).
The first available maximum has unknown
index H and −.12≤x₀≤.019998 before the
first larger x. From the adjacent gap
calculate P=√[π/(x₁−x₀)]. Take u₀=2000
and use the new thresholds for j≥1.
Choose the largest j with uⱼ≤P, or zero
if none. Set m=mⱼ and L=.99m, an integer.
At L compute

    q=πL/(x_L−x₀).

If a shorter wait could confuse the reader,
send the pair starting at an even index.
Otherwise ask if a longer wait could wrongly
win at the first start. If so, commit to
the second. The precise tests are below.
Once committed to i=0 or 1 the camera sends
bᵢ and saves only bₘ₊ᵢ to send later.
It can skip the other distant peak.

From the delivered pair form x=xᵢ and
D=xₘ₊ᵢ−xᵢ. For each h≥0 try r=πmₕ/D.
Keep integers N≥10⁷ and I passing

    (uₕ−2)² < r < (uₕ₊₁+2)²,
    |r−N/R| < w,
    |rx+Nπ/2−Iπ|+λ|r−N/R| < B,

where λ=1.2772585 and (w,B)=(.35,.99)
at h=0 or (.31,.925) at h≥1. The search
stops once r is at or below its lower edge,
which grows faster than r. When two answers
fit, take the larger h if its I is even,
otherwise take the smaller h. The reader
has no pilot or timing information.

## Guarantees for the true label

The [531 bounds](../531-pilot/README.md#the-window-and-the-wait)
give |P−√k|<1.5 and x₁−x₀<3.15/k. Hence
both starting coordinates are in [−.12,.02]
and uⱼ−1.5<√k<uⱼ₊₁+1.5. Write V=m/√k.
Then

    161 < V < 486.

Indeed the lower bound follows from
663300/4101.5>161 and the same scaling
by powers of three. For j=0 use √k≥2000
to get V<332. For j≥1 use √k>4098.5·3^(j−1).

For a gap of d=L or m between phase
centers tₐ,tₐ₊d put v=d/√k and τ=tₐ₊d−tₐ.
Their phases satisfy

    ktₐ+Δ(tₐ)=π(H+a),    |Δ′|, |Δ″|≤.25.

Since τ≤πd/(k−.25), the longest interval is
below .523 for j=0 and .373 for j≥1. The
starting centers lie within 3.78/(k√k)
of T+xₐ by 531. The last required swing
therefore finishes before 4.5 and, for j≥1,
before 4.32, including the final 2/k margin.

At each required reading write
eₐ=xₐ−(tₐ−T). By [534's extended gate
and peak estimate](../534-timing/README.md#peak-heights-through-time-45)

    |eₐ| < C/(k√k),

with C=4.84 generally or C=4.42 through
time 4.32. Through 4.135 we may use C=4.05.
Indeed with time limit t, the relative error
at a peak times k√k is bounded by
2/√k+exp(t/2)/R^(3/2). Apply twice the log,
using |log(1+z)|≤|z|/(1−|z|).

### A single label always gives the count

At the true label apply the same bounds
to q and to the two potential endpoint
estimates rᵢ=πm/(xₘ₊ᵢ−xᵢ). Write r for
any of them. The measured gap exceeds
3.14d/k since v>159. Set K=4·10⁶,
δ=.25/K and η=4.84/(K√K). Then

    |r−πd/τ| < 2C(1+δ)/(3.14v).

The mean speed πd/τ differs from k+Δ′(T)
by at most the average distance to T
divided by four. Bound that average as
in [539](../539-adjacent/README.md#spacing-and-phase)
by η+max(.12,.02+τ/2). Using √k≥b and
τ≤πv/[b(1−δ)], our bound on
|r−k−Δ′(T)| is a convex function of v,
so its two endpoint values suffice.

| Label | b | C | Range of v | Speed error E | Phase error |
| --- | ---: | ---: | --- | ---: | ---: |
| j=0 | 2000 | 4.84 | [159,332] | .1 | .017 |
| j≥1 | 4098.5 | 4.42 | [159,486] | .058 | .0099 |

In particular |r−k|<w and |√r−√k|<.0002,
so the square-root cut admits j.
The last column bounds

    |r xₐ+π(n/2−H−a)+Δ(T)|
      ≤ (1+.35/K)C/b+E(.12+η)+(.12+η)²/8,

by Taylor expansion at T. By [512's joint
estimate](../512-window/README.md#a-bound-that-uses-the-slope),
|Δ(T)|+λ|Δ′(T)|<.84077. Adding λE and
the last column stays below B. Thus the
true count and index pass. If two counts
passed at one label they would be neighbors
since 2w<.8. Their angular errors sum
to at least π/2 and their spacing errors
to at least .4. But 2B<π/2+.4λ. At one
count B<π/2 gives a unique index.

Only adjacent labels can survive together.
For h≥0, 3(uₕ₊₁+2)=uₕ₊₂−14, whereas
increasing h by two multiplies √r by three.
The ratio of the lower edge to √r then
continues increasing.

## What the pilot can predict

We seek a bound on the change of estimate,
not an extrapolated copy of the wave.
For V≤198 use m≥663300 to obtain

    πm/(k−.25) ≤ π·198²/[663300(1−δ)] < .186.

All readings finish by 4.135 in this case.
Use the following constants.

| V | Lower bound A for V | C | Bound S on πm/(k−.25) |
| --- | ---: | ---: | ---: |
| V≤198 | 161 | 4.05 | .186 |
| V>198 | 198 | 4.84 | .523 |

Compare the center intervals [t₀,t_L] and
[tᵢ,tₘ₊ᵢ]. The distance between their
starting times is at most iπ/(k−.25).
The difference of ending times is at most
.01S+iπ/(k−.25). Interpolate at the same
fraction along each interval and integrate.
The two mean speeds differ by at most

    M=[.01S+2iπ/(k−.25)]/8,

because |Δ″|≤.25.

Now compare the **reciprocals** of the
estimates. The true inverse mean speeds
differ by at most M/(k−.25)². The additional
sensor and peak terms in 1/q−1/rᵢ are

    (e_L−e₀)/(πL) − (eₘ₊ᵢ−eᵢ)/(πm).

At i=0 the coefficients of e₀ cancel
partly. The sum of absolute coefficients
is 2/(πL). At i=1 use 4/(πL). Multiplying
back by qrᵢ≤(k+.35)² gives

    |q−rᵢ| < 1.000001 [M+2(i+1)C/(.99πA)].

Both rows give |q−r₀|<.0167 and
|q−r₁|<.0334. These estimates require
no assumption on future noise other
than its original continuous bound.

## Why one committed start works

### A possible shorter wait

Test j≥1 and q−.04<3(uⱼ+2)². If this
fails, no shorter label can pass on
either pair by the bound on |q−rᵢ|.
If it holds, a longer label is impossible
because

    3(uⱼ+2)²+.08 < (3uⱼ+18)²/3 = (uⱼ₊₁−2)²/3.

Here use the true label j with q and x₀
to learn H as proved above. Choose i=H mod 2.
The true index H+i is even. Thus j wins
against any shorter interpretation.

### A possible longer wait

If the preceding branch was skipped, set
s=3q. Test for N≥10⁷ and even I with

    |s−N/R| < .361,
    |s x₀+Nπ/2−Iπ|+λ|s−N/R| < .996.

Suppose a longer label could win on the
first pair. Its frequency would be 3r₀,
within .0501 of s. Its even index therefore
passes these tests since .31+.0501<.361
and .925+(.12+λ)·.0501<.996. So if the
test fails, choose i=0 safely.

If it passes choose i=1. For a contradiction
suppose a longer label wins on this pair
at s′=3r₁ with count N′ and even index I′.
Then |s′−s|<.1002. The adjacent starts
are within 7.56/(k√k) in their measured
gap of π/(k+d) for |d|≤.25, by 531.
Thus

    |s′x₁−s x₀−3π|
      < .1002·.12+3·.6π/(k−.25)+3·7.56(1+.35/k)/√k
      < .0235.

The two counts differ by at most one
since .361+.31+.1002<.8. Neighbors would
require the two angular errors and λ times
the two frequency errors to sum to at least

    π/2−.0235 + λ(.4−.1002) > .996+.925.

This contradicts the two tests. Thus N′=N,
forcing I′=I+3 since .0235+.996+.925<π.
Both indices cannot then be even. This
excludes every wrong choice after the
commitment, including different possible
continuations of one pilot history.

## Memory and checks

The camera needs at most three stored
maximum heights for this decision. It may
discard the unused height and pilot once
it commits. Apart from arithmetic scratch
space it needs the gate state, a constant
number of flags and integers of O(log n)
bits for indices and counts. At most two
count candidates lie in any of the camera's
frequency intervals. There is no table of
precomputed waves. The exact real numbers
in this description have no fixed bit budget.
Nor does the proof supply a physically
realized counter or logarithm circuit.

The [tests](tests.csv) contain 400 pilot
histories with two endpoint errors each.
In the shorter-wait branch 100 histories
selected the first start and 60 the second.
In the other branch 156 selected the first
and 84 the second. Of the 800 delivered
pairs 416 had two candidate labels. All
800 recovered the label, count and selected
index. Every planned sign reversal changed
the wait on the two threshold counts.

In [the controls](controls.csv), the pure
counts still select their intended labels.
Indeed for p=50·3ᵍ, n=p mⱼ and j=g,g+1,
√k divided by 3ᵍ is respectively between
3642 and 3643 or between 6308 and 6309.
These lie inside the new bins at every g.
The lower count uses the longer-wait danger
test, while the higher uses the shorter-wait
test. Exactly as in [539's construction](../539-adjacent/README.md#pairs-the-first-start-cannot-separate),
the forced first pairs coincide. In the
wider test the candidate is exactly the
higher count, since .361<.4. Its index is
even at a=0 and odd at a=1. The lower count
thus takes i=1−a and the higher takes i=a.
All 20 cases agreed.

The [driver](causal.py) and [checker](check.py)
use the independent 145-decimal and 470-bit
primitives of [539](../539-adjacent/README.md#checks).
The same gap, scale, trigonometric and
10⁻⁵⁵ comparison guards apply. The checker
brackets each center and verifies the raw
reports against the true peak estimates.
It checks both possible endpoints after
rebuilding the choice from the prefix alone.
These are tests of realizable reports and
the decision procedure. The all-wave
guarantee rests on the bounds above.

    python run.py 543
    python -B experiments/543-causal/check.py --details
