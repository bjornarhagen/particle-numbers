# 603 · Can the receiver supply its own timing?

**Yes, on the specified arrival window
and with a calibrated launch.** A
single local intensity and its rate
of change separated the two signs
for both widths. An event detector
watching the same two signals also
worked. The narrow pulse needed far
more precision. A gain error of .1%
broke both of its event rules.

Use the ordinary blank receiver
of [601](../601-scatter/) at ε=1.
Let τ=t/w, ξ=x/w and measure

* U=C² at the center,
* V=∂τU at the center,
* F=C² at ξ=6.

F behaves as a homogeneous background.
No pulse or scattered field can reach
that site before τ=2.125. The nearest
initial pulse ends at ξ=1.5, a distance
of 4.5. The periodic image is farther.
There is no direct sign cue in F.

## An instantaneous observation

Suppose the observation is somewhere
in [1.875,2.125] in normalized time.
Compare every possible time on the
matching curve to **every** possible
time on the opposite curve. The table
gives the minimum max-norm separation
on the computed polygons.

| Reading | Width 1 | Width 1/8 |
|---|---:|---:|
| U | 0 | 0 |
| U−F | .00016637 | 0 |
| U,V | .00020645 | 3.390 × 10⁻⁹ |
| U,F | .00008465 | 6.287 × 10⁻¹⁰ |

Errors of less than half the gap
in each component keep the two sets
disjoint. For the subtraction, each
of U,F can contribute to the error,
so use one quarter of the gap.
At w=1 both pairs and subtraction
survived the full 10⁻⁶ test. At
w=1/8 both pairs survived 10⁻¹⁰
but only U,V survived 10⁻⁹.

The additional data help for two
different reasons. On this window
F moves monotonically and acts as a
time reference. V measures how fast
the local state passes a given level.
These slopes differ for the two signs.
A single U value alone can refer
to either sign at different times.

## Let a crossing trigger the reading

Use 601's midpoint of U at τ=2.
Watch U from launch. In the wide
case its **first rising** crossing
follows an earlier falling one.
In the narrow case take the first
falling crossing. Read either V or F
there. Threshold each at its nominal
midpoint. In both cases matching signs
give the smaller V and larger F.

| w | Matching τ | Opposite τ | V half-gap | F half-gap |
|---|---:|---:|---:|---:|
| 1 | 2.003438 | 1.996632 | .00039634 | .00012583 |
| 1/8 | 1.999999855 | 2.000000145 | 3.659 × 10⁻⁹ | 1.056 × 10⁻⁹ |

Allow a fixed unknown threshold bias
and a separate observation error of
the same maximum size. At 10⁻⁶
both wide margins remain positive.
At 10⁻⁹ the narrow V margin stays
positive at 2.226 × 10⁻⁹ while
F fails with −9.433 × 10⁻¹⁰.
Both narrow rules pass 10⁻¹⁰ and
fail 10⁻⁶. In a separate gain test,
multiply all readings by .999 or
1.001 using the original thresholds.
All four wide sign and gain cases
passed both rules. None of the four
narrow cases did. Missing the event
window counts as failure.

The instantaneous rule requires
the calibrated trajectories. The
event rules require monitoring,
direction and a level detector from
launch. The tests assume constant
threshold bias, ideal triggering and
no latency. A noisy instantaneous
crossing can chatter. Unknown pulse
width or gain could shift all levels.
Measuring V requires a derivative and
the width scale. Using F at the same
time needs synchronized data or a
later comparison. An immediate
distant reading is unavailable.

## Numerical checks and a missed target

Run `python trigger.py` and
`python check.py --details` with
NumPy beside 601. The [plan](PLAN.md)
defines the tables. The divided
Fourier solver tests segment crossings
and minimizes distances to edges.
For disjoint segments there is a
nearest pair containing an endpoint.
For parallel segments slide along
the common direction. For nonparallel
segments an interior positive minimum
is impossible since their difference
can move in every direction. The
physical finite-difference replay
uses a different test. For each pair
it expands the polygon of differences
by a square until the origin lies
inside. Check the supporting lines
normal to the two segments and the
coordinate directions.

The original 256 and 512 steps per
unit τ missed the 10⁻¹¹ refinement
target. At w=1/8, matching signs,
10⁻⁶ bias, linear interpolation gave
V margins −1.42968851 × 10⁻⁶ and
−1.42941091 × 10⁻⁶. Their difference
was 2.776 × 10⁻¹⁰. This test places
the event close to a mesh vertex
and is sensitive to the interpolated
slope. We retained that diagnostic
and subdivided the two narrow event
segments touching τ=2 into 128 each
by four-point cubic interpolation.
The original vertices and the entire
instantaneous distance test remain
unchanged. A dimension error in the
replay polynomial matrix was corrected
before comparison. The narrow replay
margins then changed by at most
3.15 × 10⁻¹³ on refinement and
4.12 × 10⁻¹⁴ between methods. The
overlapping U check against 601
agreed within 4.89 × 10⁻¹⁵.
The polygon distances are numerical
evidence for these preparations.
They do not bound continuum errors.
