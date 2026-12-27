# 550 · Can a wave make and retain a branch decision?

Use a second copy of [the ring equation](../540-tail/PLAN.md)
in its spatially uniform real mode. Apply
two opposed analog pulses. Try to implement
one subtask of [543](../543-causal/), the
choice between its shorter-wait and
longer-wait tests. Keep the launch wave,
sensor error, gates and waits of 543.

This device has a matched **physical**
clock. Unknown retiming between the wave
and the device is excluded. Assume external
gate detection, storage of measured analog
heights, local counting, gain programming
and reset. The device is to receive scaled
brightness readings without either the
answer or their precomputed difference.

## Prediction

Use j≥1, U=uⱼ, h=1/U², m=mⱼ and L=.99m
from 543. At j=0 always use the longer-wait
test without a device. For j≥1 write

    Q₋=3(U+2)²+.04,    Q₊=3(U+6)²−.04,
    D*=πL(1/Q₋+1/Q₊)/2,
    λ=(√17−1)/4,    a=λ+.5,    G=exp(a D*).

At q=πL/(x_L−x₀)≤Q₋ the device should
signal branch 1, handling any shorter
competitor. At q≥Q₊ it should signal
branch 2, handling a longer competitor.
Between these thresholds either branch
should suffice.

### Device

Starting at u=v=0 solve

    u′=v,     v′=u−u³−v/2+f.

Use two rectangular forces, width h each,
beginning at the downward .04 gate exits
for offsets 1,L plus respective delays in
[0,10h]. Their signed areas are

    −.1 b₁(1+ε₁),   +.1 G b_L(1+ε_L),

with |εᵢ|≤100h and f=0 otherwise. Measure
z=v+a u at the end of the second pulse.
Negative gives branch 1, positive branch 2,
zero gives either.

For required decisions predict the correct
sign with |z|>20h at that time and through
the endpoint deadline. Predict eventual
convergence of u to the same sign, with
no further force. But u itself should
still be negative and |u|<.1 until at least
the center of peak m, for either decision.
Check how bandwidth, timing, gain and read
precision scale. Do not assume this one
subtask supplies the whole selector.

## Cases

For j=1,2,5,8 use cases c=−2,−1,0,1,2
with k respectively

    (U+4)², 3(U+2)², 3(U+4)², 3(U+6)², (3U+16)².

Use the pure wave n=Rk and H=n/2. Put
b₀=F and use the exact center dampings
at 1,L with opposite offsets ±.9ρ n^(−3/2)
in that order, ρ=−1,0,1. For each use
ζ=−1,0,1 and take first and second pulse
starts at offsets (6+3ζ)h and (6−3ζ)h
from their respective phase centers.
Use ε₁=−100ζh, ε_L=100ζh.

Predict the initial gap always selects j.
The sign should match c when nonzero.
For c=0 predict either branch is safe
and z is positive exactly when ζ≥0.
Save 180 rows in tests.csv with fields

    j,case,rho,zeta,n,m,L,need,u,z,late_u,late_z

Use need=−1,0,1 for required negative,
either, required positive respectively.
Record Uu and z/h at pulse completion and
again at the center of peak m. Scale all
four by 10⁶ and round down.

## Controls

For the same j use c=−1,1 with ρ=ζ=0.
For each run modes 1,2. In mode 1 use
G=1 with normal timing, predicting a
negative result for both. In mode 2 use
normal gain but multiply the time between
pulse starts by .5 at c=−1 and by 2 at
c=1. Predict the wrong sign for both.
Record 16 rows in controls.csv with fields

    j,case,mode,n,need,u,z

Use the same scaling at pulse completion.
These controls change device assumptions.

## Checks

Use independent numerical solutions,
including a residual check, and separate
verification of analytic margins and peak
feasibility. Treat convergence as an
analytic question. Report failed margins,
ambiguous rounding and wrong decisions.
Check all rows by default and give extra
output with --details.
