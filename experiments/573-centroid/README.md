# 573 · One extra bit from the energy distribution

**The energy and momentum can agree
while the energy is in different places.**
In [566's](../566-invariants/) two
launches, one threshold on a spatial
moment separates the ambiguous cases
in our calculation. It fails if used
by itself on all releases.

The result for continuous release times
is conditional on the numerical errors.
A second test uses only the simulated
clock ticks. The signal signs remain
indistinguishable under simultaneous
reversal. We read their product.

## A measurement after release

Use n=30, shift −5/8 and input amplitudes
.68 and .71. Keep the first sign positive
and use both signs for the second pulse.
Release at an unknown q. Read at a common
time t=16. With v the detector and w=v_t,
write its energy density and integrals

    e=(|w|²+|v_x|²+|v|²)/2+4|v|⁴,
    E=∫e dx,    P=−∫Re(w̄ v_x) dx,    Q=∫Im(v̄ w) dx.

Keep [566's readout](../566-invariants/)
A=E/|Q|, B=P/|Q|. Add

    K=(∫ x e dx − t P)/|Q|.

The center of energy is ∫ x e dx/E.
After release it moves at speed P/E.
Thus K is A times its position
extrapolated along this free trajectory
back to t=0. This uses the known clock
origin, without needing the release time.

Here is a direct proof on the periodic
interval [−48,48]. While coupled let
F=2(1−|u|²)v. After release let F=0.
Then

    w_t=v_xx−v−16|v|²v+F,
    e_t=∂ₓ Re(w̄ v_x)+Re(w̄ F).

The detector's initial support is
[1,17]. Its equation is homogeneous
in the detector at v=0. Finite speed
keeps it away from the cut for t<31.
So the boundary term vanishes when
integrating x e_t by parts. The free
part contributes P. Since Q is conserved,

    |Q| K′=∫ x Re(w̄ F) dx − t P′.

This is zero after release. The values
of the fields and velocities are
continuous at the switch. K evaluated
immediately at q is therefore the same
as K at 16. These statements require a
known unwrapped coordinate on this time
interval. The formula with x in a fixed
period does not stay valid once a wave
can cross the cut.

## Why a bit can help

Suppose we have a calibrated table of
possible A,B for each sign. If a measured
pair fits only one sign, read that sign.
If both signs fit, consult the bit
K above or below a fixed threshold.
The bit is the additional output. Its
computation still needs a measurement
over the field, spatial weights, a
clock, normalization and a comparator.

Take [566's restricted windows](../566-invariants/README.md#could-even-a-nonlinear-reader-fail),
[14.5,15.5] for matching signs and
[12.875,13.75] for opposite signs. We
also tested the **full** interval
[12.875,15.5] for either sign. The
result did not require knowing which
sign waited longer.

The table shows panel counts and signed
K margins from [controls.csv](controls.csv).
A positive margin is half the gap in
K between the two retained sets. A
negative value indicates overlapping
range bounds. The error ε applies per
coordinate at each sampled node.

| Windows | ε | All panels, margin | Panels after A,B test (+,−) | Margin after A,B test |
| --- | ---: | ---: | ---: | ---: |
| Restricted | 10⁻⁶ | −.25227 | 13, 14 | **.01244** |
| Full | 10⁻⁶ | −.33853 | 13, 14 | **.01244** |
| Restricted | .002 | −.25427 | 1476, 1792 | −.23463 |
| Full | .002 | −.34053 | 1563, 4567 | −.24185 |

For ε=10⁻⁶, after the A,B test, the
matching K interval fits inside
[20.75760,20.76296] and the opposite
one inside [20.72828,20.73274].
**Report matching signs if K>20.74517**
in this ambiguous set. Either window
choice allows a further K reading error
below .01243. With ε=.002 the same
method is inconclusive. We have not
ruled out another reader at that error.

For K alone there is stronger evidence
than the overlap test. At the ends
of the restricted windows, matching K
goes from about 21.0741 to 20.3897.
Opposite K goes from 21.0200 to 20.5703.
Even allowing .002 at each end, the
intermediate value theorem forces both
curves to attain K=20.8. Thus K alone
cannot decide the sign product for
unknown release under these assumptions.

### The 16-bit tie

Keep every second measured time and
round A and B to 16 fractional bits,
ties upward. In the numerical table
both window choices yield exactly one
shared code, **(154276,−137322)**.
The two cases are

| Product | q | K |
| --- | ---: | ---: |
| +1 | 14.5 + 433/1024 | 20.7608085677 |
| −1 | 12.875 + 440/1024 | 20.7310338054 |

Threshold 20.74592 gives a margin near
.01489. The threshold 20.74517 above
also works. This is a finite simulation
of the quantizer. We do not certify
where the true A,B lie relative to all
rounding boundaries.

## Interpolation and the error budget

We computed both coupled trajectories
in [tests.csv](tests.csv) at 1/2048
spacing, giving 5,377 nodes. For each
panel we use a box covering the smaller
to the larger of the endpoint readings
per coordinate. Enlarge by ε and a
curvature term on each side. Retain a
panel if its A,B box overlaps any
opposite box in **both** coordinates.
Touching counts. K bounds on the
retained panels must then cover every
possible K at an exact A,B collision.

To see the curvature term, differentiate
K′ along the coupled wave. The expression
for |Q|K″ contains the integrands of
[566's E″ formula](../566-invariants/README.md#how-much-can-the-curves-bend)
multiplied by x. When integrating the
v_xx term by parts there is one extra
term −∫Re(v̄_x F) dx=P′. It cancels the
−P′ from the time derivative of −tP′.
What remains besides the weighted
integrals is −tP″. Using |x|≤48 in
the same absolute estimates gives

    |K″| ≤ (48·93 + 16·36) A = 5040 A.

The largest measured A was below 2.412.
With ε≤.002 and |A′|≤9A, even replacing
2.412 by 2.48 gives A≤2.482 exp(9/4096)
<2.5. Use |K″|≤12600 and |A″|,|B″|≤250.
Linear interpolation errors are bounded
by these constants divided by 8·2048².
The boxes use .000376 for K and .000008
for A,B, rounded out. For noisy A,B, the
sum of the nodal and reading errors
must fit the assumed ε per coordinate
to use the same boxes.

### Calibration matters

Replacing all position and time labels
by x+δx and t+δt changes K to

    K + δx A − δt B.

At exact equality in A,B common offsets
therefore preserve the K difference.
A fixed threshold still needs calibration.
Since |B|≤A<2.5, the absolute change
is below 2.5(|δx|+|δt|) for nonzero
offsets. With no other K reading error
and the smaller ε assumption, a sum
below .00497 fits the common .01243
margin. This bound assumes the field
has stayed away from the cut and the
reading is after release. Different
launch positions, misidentified times
during coupling or a sampling aperture
that omits part of the detector need
separate tests.

## Independent checks

The [driver](centroid.py) uses Fourier
derivatives. The scaled [replay](check.py)
uses the finite difference Laplacian
and the identity

    ∫ x |v_x|² dx = −∫ x Re(v̄ v_xx) dx.

The extra integral after integration
by parts is a total derivative of |v|²
and vanishes. One program checks the
boxes in batches. The other sorts on
the first coordinate and narrows the
candidate range before testing the second.
All comparisons use the displayed
integers, as specified in the [plan](PLAN.md).

The fine finite difference replay
differed from the table by less than
1.3·10⁻⁸ per coordinate. On both fine
grids the relative energy and charge
drift stayed below 8·10⁻¹¹. Free
branches from both releases of the
quantized tie kept K to within 6·10⁻⁹
at times 16 and 20. Each solver also
passed the 10⁻⁷ edge test.

This agreement supports the smaller ε
numerically. [569](../569-certificate/)
bounded the errors in R on a different
grid. It does not supply the K bounds
here. The threshold is calibrated on
these trajectories. Different pulses or
a new detector strength require new tests.

    python run.py 573
    python -B experiments/573-centroid/check.py --details
