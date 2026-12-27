# 642 · What could distinguish two-way interaction?

**Even the small nonlinear signal
from [632](../632-contrast/) survives
when neither source can react.**
The receiver still responds differently
to a second input depending on the
first. A deliberately mistimed linear
instrument can also pass our test.

The full equations do move the
sources. We detect their return
influence by comparing two simulations
at much higher precision. This
separates two specific equations.
It cannot identify a mechanism from
a single receiver reading.

## Two checks

Use physical intensities X and Y.
Both pulses last h. Set Ω=√2
and T=π/Ω. The starts are T
apart except in timing controls.
Write x=C−1 for displacement and p
for velocity. Start at x=p=0.

1. **Repeat an input.** Set X=Y=Z.
   After the second pulse, can we
   distinguish Z=.03,.04,.05 from
   Z=.10,.11,.12 by the energy left
   over? Use E/h⁴ > .00065536 for
   high. Either pulse by itself
   contains this label.
2. **Cross the inputs.** For each
   pair of low and high values of X
   and Y in the [plan](PLAN.md), run
   all four combinations. Compare how
   much changing Y affects p at each X.

       M = (p₁₁−p₁₀) − (p₀₁−p₀₀)

   If p=f(X)+g(Y) the two changes
   agree and M=0. Nonzero M rules
   out this addition of separate
   responses with the same schedule.
   Our external program performs this
   test. The receiver has no access
   to the other three runs.

## Results

The [repeat table](tests.csv) uses
h=j/32, j=1,2,4,8,16. The third
column below counts correct labels
over all 30 repeated inputs. All
these counts survive score errors
up to .0001. The last column uses
the [crossed table](controls.csv)
at h=1/32. It counts how many
of three input sets have M/h³
above half the prediction L from
632, defined below.

| Mode | Mechanism | Repeat hits | Crossed above cut |
| --- | --- | ---: | ---: |
| 0 | Coupled waves of 632 | 30 | 3 |
| 1 | Freeze each source intensity | 30 | 3 |
| 2 | Also remove dependence of the push on x | 30 | 0 |
| 3 | Keep that dependence but make restoring force linear | 15 | 0 |
| 4 | Ordinary linear drive and receiver | 15 | 0 |
| 5 | Linear, delay second start by .16h | 30 | 0 |
| 6 | Linear, advance it only for high Y | — | 3 |

The failures on repeated inputs
were all missed highs. Mode 4
cancels exactly by half-period
rotation. Mode 5 has a small
residual proportional to input
level, enough to pass. Its fixed
delay still gives M=0. Mode 6
was designed to fool the second
test. It requires a clock that
depends on which Y was sent.

At h=1/32 the relative errors
against L were at most .35%, .58%
and .016% in modes 0, 1 and 6.
The fifth-order prediction H below
was within .23%. All passed the
planned 5% test. At h=1/2, mode
0 fails all three crossed cuts
while 1 and 6 still pass.

## Why the same decisions arise

In modes 1–6 a prescribed intensity
Z equals X then Y in the contacts,
zero in the gap. Use

    x″ = −2x − A(3x²+x³) − 2Z(1+B x).

Here (A,B)=(1,1),(1,0),(0,1)
in modes 1,2,3 and (0,0) otherwise.
The drive maintains the prescribed
force externally. With constant Z,

    E + 2Zx + BZx²

is conserved, where E=p²/2+x²+
A(x³+x⁴/4) is the released energy.
Thus changing the force supplies
or removes work. Mode 0 uses the
two-way rotating source of 632
with its preparation and switching
costs. These models need different
apparatus.

### The first two signals

For nominal starts, the expansion
in 632 extends directly to A,B.
The first contact gives −Xh² in x
and −2Xh in p to leading order.
At time T the linear return gives
−Xh² and +2Xh. The leading
displacement from the quadratic
restoring term during the gap is

    −6A X² h²/Ω ∫₀ᵀ sin³(Ωt) dt = −4A X² h².

The B term during the first contact
changes p at order h³, too small
to enter this displacement. Thus
at fraction r of the second contact,

    x = h² F(r) + O(h³),
    F = −X − 4A X² + 2Xr − Yr².

For X=Y=Z, the final p is O(h³)
and E/h⁴ tends to 16A²Z⁴. This
already works with B=0. A linear
receiver delayed by .16h has
instead x=2(.16)Zh²+O(h³) at
release by free rotation, so its
E/h⁴ tends to 4(.16 Z)².

For the crossed test, integrate
−2(1+BY)x over the second contact.
Since ∫₀¹F=−4A X²−Y/3, the only
mixed contribution to p at order
h³ is 8AB X²Y h³. The first
contact and return only depend
on X. Putting ΔX=X₁−X₀ and
ΔY=Y₁−Y₀, we get

    M/h³ → AB L,     L=8(X₁²−X₀²)ΔY.

Mode 0 has A=B=1 to this order.
The source intensity first changes
at order h⁴, as derived in 632.

For mode 6, set a=Ωh/2 and
sinc(a)=sin(a)/a. Advancing the
second pulse by βh changes the
first pulse's velocity contribution
at release by

    2Xh sinc(a) [cos(a−Ωβh)−cos(a)]
    = 2X β(1−β) h³ + O(h⁵).

Apply that advance only for Y₁.
Then M/h³ tends to 2ΔX β(1−β).
The smaller root of β(1−β)=
4(X₁+X₀)ΔY makes this equal L.
This is an explicit timing confound
tuned to each input set. It would
require knowledge outside the
receiver, even in a linear system.

### Where the returning influence enters

Compare modes 0 and 1. Use A=B=1.
In mode 0 let v be the second
source and I=|v|². At C=1 it
would rotate uniformly as prepared.
The leading acceleration difference
is −4h² F(r)v(0). Integrating twice
as in 632 gives

    I(r)−Y = −8Y h⁴ ∫₀ʳ (r−u) F(u) du + O(h⁵).

In the receiver this contributes
−2(I−Y)(1+x) to acceleration.
Effects from the first source alone
enter p at order h⁵ and are
independent of Y before the second
contact. Indeed its intensity also
moves by O(h⁴), so the first
contact changes velocity by O(h⁵)
relative to mode 1. The smooth
free flow over a bounded gap keeps
the resulting state difference
O(h⁵). Its contribution through
the second force is O(h⁶) after
integration. The remaining incoming
velocity difference cancels from M.

Integrating the displayed intensity
correction over the second pulse
gives this additional velocity

    8Y h⁵ ∫₀¹ (1−r)² F(r) dr + O(h⁶)
    = 8Y h⁵ (−X/6 − 4X²/3 − Y/30) + O(h⁶).

Take the four differences and divide
by h⁵ to obtain

    (M₀−M₁)/h⁵ → H = −4ΔX ΔY [1+8(X₁+X₀)]/3.

For the first crossed set with X
from .03 to .10 and Y from .035
to .095, H=−.011424. At h=1/32
we measured −.011439. The unscaled
M difference is only −3.41 × 10⁻¹⁰.
The cubic signal in mode 0 is about
1.34 × 10⁻⁷ before scaling.

### Precision and reproducibility

At h=1/32, errors up to 1.6 × 10⁻⁸
per velocity keep all the crossed
decisions on the same side of their
cuts. The error in M is at most
four times the velocity error.
Resolving even the sign of M₀−M₁
by the same argument takes eight
readings with errors below about
4.2 × 10⁻¹¹ each, assuming exact
inputs and timing. An error of
.0001 in E/h⁴ corresponds to
9.54 × 10⁻¹¹ in E here. Precision
and timing are real requirements
of these proposed diagnostics.

Run `python run.py 642` and
`python -B experiments/642-separation/check.py --details`.
The [driver](separation.py) uses
RK4 at 384 and 768 steps per unit.
The [checker](check.py) uses
Taylor series at 8 and 16 or
exact harmonic arcs. For mode 0
they reuse the separate 632
implementations. Both conserve
each segment's energy within
1.9 × 10⁻¹³. Refinement and
replay errors were below 2 × 10⁻¹²
in velocity, 2.8 × 10⁻¹² in
scaled energy, 1.8 × 10⁻¹² in
cubic and 1.6 × 10⁻⁹ in the
fifth-order coefficient. Decisions
agreed throughout. Saved velocities
use 10⁻¹⁵ units, scaled energies
and cubic scores 10⁻¹². Compute
the fifth-order coefficient from
the difference of cubic scores
divided by h².
