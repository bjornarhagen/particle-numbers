# 646 · Why does the preferred clock move?

The negative first-interval errors
in [639](../639-copy/) and
[640](../640-margins/) failed
earlier than the positive ones.
While checking the equations we
noticed the exact identity

    V=C′+iΩ(C²−1)/2,    Ω=√2,
    V′=C(iΩV−2I),       |V|²=2E.

Here I is the instantaneous source
intensity, zero in free motion.
Where C>0 a change of time
dτ=C dt makes this a linear
oscillator driven by I in τ.
The change of time and the drive
still depend on the actual waves.

## Predictions before trials

Keep 639's fresh launches, fixed
thresholds and g=1/32. Let
δ=.01, X=Y−s, Z=gY. Write d=T+u,
f=T+v, T=π/Ω. To first order in
h predict two effective spacings

    D=d−δh X(1−cos Ωd)
    F=f−δh [X(cos Ωd−cos Ω(d+f))+Y(1−cos Ωf)].

Predict areas proportional to
X and the following adjusted
second and third levels.

    B=Y[1−Ωδh X sin Ωd]
    A=Z[1−Ωδh (X sin Ω(d+f)+Y sin Ωf)].

Compare four approximate scores
from |A+exp(iΩF)(B+X exp(iΩD))|
using no corrections, time alone,
area alone and both. Keep h fixed
in physical time. Predict maximum
absolute errors over each control
grid drop by at least 3 when h
halves from 1/256 to 1/512 with
both corrections. Expect that
error below .001 at h=1/512 and
smaller than either partial model.

For s=0,v=0 predict the nearby
minimum of R² occurs at

    u*=δYh k + O(h²),     k=2/(1−g)−g.

Treat this as an analytic prediction.
Estimate the location from the
measured squared scores at three
points symmetric about **zero**,
with spacing δYh times 3 then 6,
by fitting a quadratic separately.
Predict both estimated u*/(δYh)
within .01 of k at h=1/512 across
all Y, and closer to k than 2
(the time-only prediction).

Finally compare no correction with
two fixed first-clock offsets
δMh k using M=8,12. Only the known
input range and h set them.
Expect fewer errors with M=8
than M=0 over the whole j=8
grid. Try to break both corrections
for individual timings and at long
h. Neither estimate nor read C
to select the offset. Count the
new cost of controlled timing.

## Tables

Both tables use j=1,2,4,8,16,32,64
for h=j/512, y8=32,37,51,64,77,91,96
for Y=y8/8. Store

    j y8 s M a b u R bare time area both answer E

Round u, R, the four predicted scores
and E to nearest 10⁻¹². All other
columns are integers. Keep full
precision for decisions with ties
treated as misses (code 2).

In tests.csv loop over j, y8, s=0,
M=0, a=−6,−3,0,3,6 and b=0 in
that order. Here u=aδYh and v=0.
Write 245 rows.

In controls.csv loop over j, y8,
s=−1,0,1, M=0,8,12 and the
following (a,b) pairs in order.

    (0,0), (−190,0), (190,0), (−205,0), (205,0),
    (0,−4000), (0,4000), (−190,4000), (190,−4000)

Use u=a/10000+δMh k, v=b/10000.
Write 3969 rows. Overlapping
trials with 639 and 640 and
repeated trajectories are checks,
not independent observations.

Use 639's two solvers at two
resolutions. Require decisions
to agree, reported continuous
values to agree within 10⁻⁷ and
energy residuals below 10⁻⁸.
Report sensitivity of estimates
to rounding and numerical method.
No fitting to test results.
