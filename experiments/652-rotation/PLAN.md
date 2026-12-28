# 652 · Can the free rotation select a useful memory?

The project proposed combining
the period correction from [646](../646-phase/)
with the task in [650](../650-evidence/).
Can the **ordinary velocity cuts**
gain from one previous comparison
with no lookup, switches based on
observations or external decoding
between encounters?

## Contract

Choose a persistent hidden law A
or B equally. In each of two pairs
take s uniform on −1,0,1 and q
independent, with the integer weights
below divided by 40. Given both
laws the draws in the two pairs
are independent.

    q   −2 −1  0  1  2
    A    1 16  6 16  1
    B    4  4 24  4  4

Within a pair X=Y−s+q, so Y−X=s−q.
Write o for the old difference and
d for the current one. Predict the
current s only. The old and new Y
are independent and uniform from
5.63,7.63,9.63 and 5.83,7.83,9.83
respectively. Every old pair is
crossed with every current pair.
Check also opposite laws and
independent choices of law with
the apparatus unchanged.

## Design

Use [632](../632-contrast/) fresh
rotating launches at intensity
δ=.01 times each level and C=1
at rest initially. Start old X,Y
at 0,T with T=π/√2, each lasting
b=.4h. Start current X,Y at
2NT+e,(2N+1)T+e for h each.
Only C,C′ travel between contacts.
Read D=−C′/(2δh) at final release.
Report the sign of D outside
[−.5,.5], zero inside.

By 646 the previous velocity kick
produces an extra period to leading
order 3π(δbo)²/√2. Choose

    N=round(1/(54δ²b²))

giving accumulated angular lag
near πo²/18. At e=0 predict

    D → d+.4 o cos(πo²/18)

as h→0. The previous signal can
change the decision for |o|=2,
while the largest |o|=3 rotates
almost out of the velocity reading.
This relies on a very long and
precise external schedule.

## Predictions before trials

* Expect 7/12 for the best raw
  current-pair reader without
  history, gain 1/480 with both
  pairs and gain 1/720 under our
  ordinary cuts in the ideal limit.
  Check exact rational counts.
* Prove or disprove that every
  affine score of the two observed
  differences, followed by ordered
  thresholds, is limited to 7/12
  under persistence. Check the
  comparable linear oscillator,
  including finite pulse widths.
* Expect the nominal wave to match
  every limiting decision at
  h=1/128 and 1/32 even with ±.02
  error. Challenge this with ±.11,
  a longer h, phase errors and
  retuning N. Expect reset to erase
  the gain. Expect nonpositive
  gains under opposite or independent
  laws and at half the nominal wait.
  Quantify timing sensitivity and
  comparison to the lookup in 651.

## Numerical design

Use j=1,4,16 with h=j/128 for
mode 0. For all other modes use
j=4. Set e=0 unless specified.

| m | Change |
|---:|---|
| 0 | Nominal |
| 1 | Reset C,C′ before current X |
| 2 | Set N=3, also test direct long flight |
| 3 | e=−.30 |
| 4 | e=+.30 |
| 5 | N at 80% of nominal |
| 6 | N at 125% of nominal |
| 7 | N at 50% of nominal |
| 8 | N at 150% of nominal |

Scale before rounding N to nearest
integer. Include no hidden timing
correction. For every trial let
P be the true free period just
after the old Y. Write Δ=P−2T.
The free gap until the third launch
can subtract N−1 whole periods,
leaving

    t=T+e−b−(N−1)Δ.

Check this is positive throughout.
Use the series from 646 and an
independent evaluation by stable
quadrature. Avoid subtracting two
nearly equal periods. In mode 2
also integrate the full flight
without skipping and check the
result before any final decisions.
Analytic prediction for each setting
uses d+.4 o cos(√2e−3πδ²b²No²)
except in reset where it is d.
Report controller timing and
resources separately from the
accelerated simulation.

## Tables

Write tests.csv in increasing
order m,j,oldY,Y,o,d, both Y
values in hundredths. Use o,d
from −3 through 3. Record 4,851
rows of the following fields.

    m j oldY Y o d N excess gap limit linear D answer

Save Δ as excess in units of
10⁻¹⁵. Save t as gap and all
three scores in units 10⁻¹².
Round to nearest. Keep decisions
and other columns as integers.
Compute period and gap before
any reset.

Write controls.csv in increasing
m,j,prior,current order, with
laws 0 for A and 1 for B. Save
44 rows of exact integer weights.

    m j prior current total blind limit linear wave safe02 safe11

Each total is 9·120². Blind uses
sign d. Limit, linear and wave
apply the ordinary cuts. Safe
columns count correct decisions
even for worst-case errors of
.02 or .11 in D.

Use the direct RK4 and intensity
Taylor solvers of 632, each at
two resolutions. Require absolute
refinement and independent replay
differences below 10⁻⁷ for excess,
residual gaps and scores including
the mode 2 direct check, balance
errors below 10⁻⁸, matching
decisions and exact integer totals.
Use independent weighted scoring
from the laws. Keep failed
predictions and disclose any
necessary changes.
