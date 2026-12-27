# 558 · Can discrete frames run the causal camera?

Keep [554's integer camera](../554-precision/)
and the pure carrier of [536](../536-visibility/).
Replace continuous gate and peak detection
by a stream of finite-rate readings. Assume
a calibrated physical sample interval and
a known band 10⁷≤n≤N≤48·10⁶, n≥.8N.
This is a stronger clock assumption than
in 543. The camera still receives no n,
absolute peak number or wave phase.

## Predictions

Take R=5/2, k=n/R, ε=n^(−3/2), M=16N
and Δ=πR/M. Start observation at launch.
Use frames nominally at t=(l+φ)Δ for
l=0,1,… with unknown 0≤φ<1. Allow
absolute timing jitter ≤.01ε/k per frame
without reordering or sampling before
launch. Allow arbitrary measurement
errors ≤.10ε, using a smaller budget than
for continuous peak sensing. Round frame
values at 56 fractional bits, ties up.
Use the same .04, .10, .04 gates.

Predict one measured maximum per return
through the required waits and recovery
of the correct label, count and selected
index using the following interpolation.
Seek an analytic bound over the stated
band, separately from the numerical runs.

### Streaming and peak rule

Count downward entries to the .04 gate,
armed again at .10. Select the first such
entry at or after a trigger frame. Use
the following swing as the first available
start. For analysis its index is H. Keep
the measured list local to this start.
The trigger is l=(500+a)M/1000 rounded up
for integer a from −7 through 1. Stop at
frame ceil(.572M) exclusive.

In each required swing take the greatest
sample between the two low gates, earliest
on a tie. For each of the two unit cells
beside that sample use the 22 frame values
at relative indices −10 through 11 from
the cell's left endpoint. Interpolate the
degree ≤21 polynomial through these points.
Maximize on the mesh of step 2⁻¹⁸ on both
cells together. Round this maximum once
to 554's grid. Use exact integer arithmetic
on the frame codes. A certificate of strict
concavity permits binary search on each
mesh, otherwise scan. Wait for the stencil
to arrive before using a result.

Use only four interpolated readings, at
local peaks 0,1,L,m+i. Choose j and m from
0,1, commit to i at the pilot L=.99m
after its stencil arrives, then transmit
the two codes at i,m+i as in 554. The
proof target is an error below ε before
the final rounding. Search for failures
from sample loss, a shifted clock, noise,
ill-conditioned interpolation or too
little remaining time.

## Test stream

Synthesize samples at the actual grid
times using the leading two terms in
[534's expansion](../534-timing/README.md#peak-heights-through-time-45)
for the pure wave. With A=exp(−t/2),
c=−1+17t/32−3(1−A)/4 and z=kt, use

    W(t)=A[cos²z + (c/k) sin(2z)].

Bound the omitted terms relative to ε.
At frame l shift the nominal time by
σ(−1)^l .01ε/k and add σ .08ε cos z
to W evaluated at this shifted time.
Use the following rows in order.

| N | n | 8φ | a | σ |
| ---: | ---: | ---: | ---: | ---: |
| 12000000 | 10000003 | 1 | −7 | −1 |
| 12000000 | 10101024 | 3 | 0 | 1 |
| 12000000 | 11876543 | 5 | 1 | −1 |
| 48000000 | 42631246 | 7 | −2 | 1 |

Stream the entire frame menu from launch
in chunks. Reduce phase by integer modular
arithmetic and refine threshold comparisons
and all required stencils at high precision.
For each trial predict the correct reader
answer, no missed gates, strict concavity
in both cells of each required stencil and
a maximum error below .90ε relative to
the center damping at each required peak.
Predict labels 0,0,0,1 respectively.

In tests.csv give four rows with columns

    N,n,phase,a,sign,frames,gates,H,j,m,L,branch,i,b,far,decoded,count,index,error

Give phase as 8φ and gates as the number
of low entries before stopping, including
the first after launch. Use the actual
two integer codes b,far and the maximum
over four interpolated heights before
final rounding of the absolute error
relative to exp[−πR(H+l)/(2n)] at local
offset l. Divide by ε, multiply by 10⁶
and round up.

## Controls and verification

For the same cases omit interpolation on
the same four swings. Predict at least one
raw maximum misses its center damping by
more than 1.01ε in each case. Give the
wait label that would follow from the two
raw starting codes, using −1 if the gap is
nonpositive after digital conversion.
No predicted label for this control.

Also try one frame per actual return,
Δ=πR/n. Use zero timing jitter and
measurement error. At φ=0 predict no
low entries before 4.49. At φ=1/2
predict no high entries after the first
dark sample, and hence no usable maxima
in either case. Check these controls using
wave bounds. In controls.csv record

    N,n,raw_bad,raw_label,aligned_low,offset_high

Use an independent calculation to check
gate counts and trigger locations, all
selected indices, fixed-grid interpolation,
camera and reader results. Check analytic
error budgets against true peak bounds.
Report cost including frame count, latency,
counter, interpolation and precision.
Replay all rows by default with --details
for extra output. Keep missed predictions
and separate the simulation approximation
from the mathematical guarantee.
