# 640 · Is 1/32 the right gain?

Keep the model, score and fixed
thresholds of [639](../639-copy/).
Consider **all** fresh Y∈[4,12]
in units of δ=.01. Take s=−1,0,1,
X=Y−s and Z=gY with 0<g<1/24.

## Predictions before new trajectories

For short contacts the scaled
amplitude response tends to

    R=|Z−exp(i√2 v)(Y−X exp(i√2 u))|.

Compare two jitter budgets. In
each, |u|≤ε and in the second
|v|≤ε independently. In the
first, v=0. For ε≤.035 put
x=2(1−cos(√2 ε)), r=1/576.
Expect correct limiting answers
for every Y and allowed timing
exactly when x is below both
of the following strict bounds.

| Clock errors | Unchanged limit | Increase limit |
|---|---|---|
| First only | (r−g²)/(1−g) | (2g−12g²)/(11(1−g)) |
| Both | (r−g²)/(1+g) | (2g−12g²)/(11+12g) |

The extremal timing trials should
use Y=12. Expect **the same
limiting tolerances** for fixed
Z=12g, with a different energy
cost. Test the predictions exactly
using rational inequalities.
Expect perfect-clock worst score
margin maximized at g=1/32, but
timing alone to favor the gain
g* solving equality of the two
corresponding bounds, near .0096.

At perfect timing challenge the
gain also with a relative gain
error budget η=.1,.25, varying
unknown to the reader. Seek the
best worst margin over all true
gains in [g(1−η),g(1+η)]. Try
the corresponding timing criterion
when both clocks have errors.
Give the required precision in
energy units and discuss what
persists for positive short h.

## Tables

For tests.csv iterate clock=0,1
(first only, both), pct=0,10,25
giving η=pct/100, then code=0,…,4
for gains

    1/32, 1/64, 1/100, timing optimum, margin optimum.

Here both optima account for η
in the current case. Write 30 rows

    clock pct code gain epsilon margin

containing downward-rounded values
in units 10⁻¹² for the nominal gain,
limiting jitter threshold ε and
perfect-timing worst signed margin.
Use standard Python rational bounds
with independent checks, including
square roots and trigonometry.

For nonlinear controls.csv write

    clock code mode j offset y s Z score answer source on off

for clock=0,1 and pct=0. Use
code=0,3 above and modes 0,…,3
giving respectively

    Z=gY, 12g, 8g, √72 g.

The last two match mean intensity
and mean free source energy on
the five Y grid. All budgets have
the same number of contacts.
Use j=1,8,64 setting h=j/512.
Offset=−101,−99,99,101 sets u
to that percentage of the limiting
threshold ε for mode 0. Take v=0
or v=−u respectively. Set y=Y in
4,6,8,10,12 and s=−1,0,1.
This gives 2,880 rows in the
indicated nesting order. Save Z,
score R, third source launch energy
and signed on/off work in 10⁻¹²
units rounded to nearest.

Expect at h=1/512, Y=12 and mode 0
at least one failure at 101% for
each clock and gain and fewer misses
inside the bound than outside. Try
to break this sign test. A timing
boundary in the limit need not
apply at a fixed duration. Keep all
failures and check conditioning.
Reuse 639's radial and intensity
solvers at two resolutions. Require
identical decisions, continuous
values within 10⁻⁷ and energy
error below 10⁻⁸.
