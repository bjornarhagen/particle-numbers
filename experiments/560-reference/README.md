# 560 · Comparing two detector readings

**A fixed threshold classified all 112
new launches at the intended site and
time.** It missed 104 of 1568 displaced
readings. The threshold used one intensity
at launch and one at readout. This makes
an unknown common gain harmless. It leaves
the reader sensitive to offsets, relative
gain drift and where it samples the wave.

## What was known in advance?

The detector field v in [556](../556-parity/)
responded to the product of two signs
encoded in the phase of u. Its original
threshold failed twice. After seeing all
those results we picked a new threshold
T=.57453. The [plan](PLAN.md) fixed T
and the site before this new test. No
launch here was used to set either one.

Measure the intensity P at the center
of the detector at launch. Save it until
the second reading Q.

    P = |v(9,0)|²,   Q = |v(−8.375,20)|²
    Return matching signs if Q ≤ T P.

P equals the squared probe strength b².
The reader needs neither b nor a division.
It does need one stored measurement, a
calibrated ratio, two known locations and
a clock. The simulation assumes reading
P leaves the field undisturbed.

The [main launches](tests.csv) use
phase amplitudes .70 and .70. The
challenge changes each independently
to .63 or .77. We also vary b and the
displacement of the first pulse. Keep
that launch variation distinct from
the [readout offsets](controls.csv).
These move x by up to .125 and t by up
to .125 on a 3 by 5 grid. We exclude
the repeated center in the offset rows
below.

| Launches | Readout | Correct | Least signed margin | Robust at G=.1 |
| --- | --- | ---: | ---: | ---: |
| Main | Center | 48/48 | .013943 | 46/48 |
| Challenge | Center | 64/64 | .010003 | 58/64 |
| Main | Offset | 636/672 | −.016281 | 570/672 |
| Challenge | Offset | 828/896 | −.020607 | 724/896 |

These are counts on a fixed grid. Reversing
both signs conjugates u and leaves v
unchanged. The 112 launches therefore
give only 56 different input cases for
the detector. Readout offsets on one run
share the same field.

## One reading can become ambiguous

Consider b=1/20 with first pulse shifted
by −7/8 and both amplitudes .63. Define
I=Q/P. At the intended site and time the
two answers are easy to separate. Moving
the sample changes the picture.

| Δx and Δt | Same signs | Opposite signs |
| ---: | ---: | ---: |
| −.125 | .5790074 | .6237646 |
| 0 | .5385970 | .5993317 |
| +.125 | .5010226 | .5597954 |

No threshold in the intended direction
separates these samples. If the endpoint
inequalities hold in the continuous model,
both responses pass through I=.57 by
continuity along this diagonal. P is the
same in both cases. Even an arbitrary
function of P and Q then cannot always
answer correctly at unknown offsets.
This argument uses the numerical endpoint
values. It leaves open a reader that also
observes the shape of the detector pulse.

## Errors in the detector electronics

Suppose the two readings give

    Y₀ = G P + B₀,
    Y₁ = G(1+d) Q + B₁.

Here G>0 is the gain at launch, d is its
relative drift, and each B is an additive
offset. At d=0, subtract the known offsets
and the comparison simply scales by G.
With no subtraction and offsets ±.001
at gains .1, 1 and 10 we counted 624
wrong comparisons among 1344 center tests.
All those errors disappear with exact
offset subtraction. Completely unknown
independent positive gains could send
any positive P,Q to any positive pair of
observations. Some gain relation is
essential for this reader.

Let m=σρ(T−I) be the signed margin.
With exact offsets and m>0, the distance
in d to the decision boundary is m/I.
The smallest such distance among the
48 main center readings was .02487.
For |d|≤.01 plus independent residual
errors of magnitude at most ε=10⁻⁷ in
each corrected reading, the least signed
margin in the comparator is

    G P (m−.01 I) − (1+T)ε.

Each error enters linearly, so the worst
signs attain this value. We count a
strictly positive minimum as robust.
With G=1 or 10 all 112 center tests
passed this stronger condition. At
G=.1 eight lost that guarantee. All
eight used matching signs, b=1/80 and
a shift of +7/8. For example, with
amplitudes .70 the allowed errors can
reduce the normalized margin by .01568
against only .01394 available. Keeping
the same gain and normalized precision
as b decreases requires absolute errors
to shrink in proportion to b².

## Checks

The [driver](reference.py) uses [551's
Fourier evolution](../551-packets/) at
768 and 1536 sites. The [checker](check.py)
instead evolves the scaled field v/b by
finite differences at 1536 and 2304 sites
as in 556. Both solve the coupled
equations, including the feedback on u.
Both compare all eight extreme error
combinations with the margin formula.

Every decision agreed. The largest
refinement change was below 1.01·10⁻⁷
and the largest discrepancy with the
saved readings below 5.47·10⁻⁸. At
the finer resolutions, relative energy
drift was below 7.51·10⁻¹⁰, edge error
below 5·10⁻¹³ and sign reversal error
below 2.02·10⁻¹².

    python run.py 560
    python -B experiments/560-reference/check.py --details
