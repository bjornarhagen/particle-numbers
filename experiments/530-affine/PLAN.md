# 530 · Find the scale from the trace

Can the camera calibrate its own gain and
offset from the trace, then send only
[515's two heights](../515-stride/)?
Suppose it observes

    Y(t)=O+G[I(t)+η(t)],    |η(t)|≤n^(−3/2),

where G>0, O is real, both are constant
on a launch, and η is continuous. Use the
same launch class, quarter-lap marker and
n≥10⁷ as in 515. There is no clock, no
external level, no cue marking a peak or
a trough, and no specified end signal.
The observer sees the launch and may
monitor continuously. It must stop after
a finite prefix. A continuous increasing
change of time may differ between launches.

## Test a prior range

Assume the camera knows a lower scale L>0
and L≤G≤QL with Q=15,811,300,000.
It first stores Y at launch. Wait for a
drop of .999999 L from launch. Track the
running minimum from this crossing until
a rise of .999999 L from that minimum.
Store this minimum as Ydark. Use

    (Y−Ydark)/(Ylaunch−Ydark)

for every subsequent comparison and
measurement. First wait for a normalized
reading at least .10, then for one at most
.04. From there apply 515's .04, .10, .04
gates, F=exp(−5π/8) and rule at γ=1/2.
With b the measured peak after the first
strictly below F, use that same b to count

    m=floor(20√[π/(1−b/F)])

more returns to get the second height b′.
Assume the local counter runs correctly.
Discard the two calibration values after
the measurements. From b,b′ alone compute

    x=−2 log(b/F),     x′=−2 log(b′/F),
    r=mπ/(x′−x),       P=rx.

Keep integers N≥10⁷ satisfying

    |r−N/R|<.4,
    dist(P+Nπ/2, πℤ)+λ|r−N/R| < π/4+.2λ,

where R=5/2 and λ=1.2772585. Predict only
the true integer survives.

Use [490's extrema](../490-ripples/PLAN.md#the-extrema-of-the-raw-signal)
and [510's expansion](../510-quarter/) to
prove the running minimum includes the first
trough, with a physical dark error smaller
than 1.003 n^(−3/2) including the noise.
In particular bound the true minimum by
1.002/k² at k=n/R. Predict k^(3/2) times the
absolute log-coordinate error is below 10
for any measured peak through time four,
and below 7.7 for the error in the difference
x′−x. Exploit cancellation of the common
denominator and near cancellation of the
common dark level. Aim for

    3.131<kx<6.294,     19.8<m/√k<28.4,
    |r−k−Δ′(T)|<.132,   |P+π(n/2−j)+Δ(T)|<.006,

with T=πR/2, j the index of b and Δ the
physical phase shift of [515](../515-stride/).
Use [512's inequality](../512-window/README.md#a-bound-that-uses-the-slope)
for the reader. Try extending the result
to arbitrary positive G if told a short
window that brackets the first trough.

## Test the need for an anchor

For Q≥15,811,400,000 predict no deterministic
finite stopping rule can always get n, even
with unrestricted storage. Try copying a
small-gain pure launch with n=10⁷ by using
a large-gain launch at n+1. Bound the
brightness of the small wave by 1+2/k²
for all time by an energy estimate. Stretch
a tiny initial interval of the large wave
over any required prefix and use allowed
continuous noise to reproduce the first
signal. Check both one-sided gain bounds.
This concerns a camera without a cue for
any true event after launch. Leave the gap
between the two ratios open.

## Checks before scoring

Use two separate standard Python programs.
Verify bounds for calibration, recovery and
the copying argument. Check each decision
and rounding with integer or rational guards.
Retain misses and open comparisons. Check
every row by default. Support extra reporting
with `--details`.

Use pure launches at n=10⁷+1, 10¹⁰+1,
10¹³+1 in order. For each use L=1 and
G=1,Q in order. Take O=10³⁰ at G=1
and −10³⁰ at Q. Vary signs e,d,p,q
independently in {−1,1} in that order,
last varying fastest. Use physical readings
before gain and offset

    1+e ε,    d ε,     Aⱼ+.99p ε,     Aⱼ₊ₘ+.99q ε,

where ε=n^(−3/2), j=floor(n/2)+2,
Aᵢ=exp(−iπ/(2k)). Check that actual noisy
maxima and the calibrated minimum can
realize those reports. Predict correct
recovery on all rows. In tests.csv give

    n,G,e,d,p,q,m,b,bprime,recovered

with the two normalized heights rounded
down in units of 10⁻³⁵. Make every decision
before output rounding.

For Q=1,10⁹,15,811,300,000,15,811,400,000,
10¹² give controls.csv in order with

    Q,trigger,copy,recovery,ambiguity

For n=10⁷, k=n/R use trigger=.999999−2Q/n^(3/2)
and copy=2Q/(n+1)^(3/2)−1−2/k².
Round both down in units of 10⁻¹². Use
flags 1 if the respective margin is positive,
0 otherwise. Predict recovery certified for
the first three and ambiguity certified for
the last two.
