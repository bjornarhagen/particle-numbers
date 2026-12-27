# 551 · A moving detector carries a record away

**A packet traveling left retained a
measurable change after meeting a packet
traveling right.** At the last two sample
times over 98% of the detector was on the
left and over 91% of the signal difference
was on the right. These are fractions of
squared field norms. The result holds for
the tested amplitude and phase signals.

Which *way* the phase turns is invisible
to this detector. It can tell a phase
pulse from an empty launch. Reversing
the pulse's angle at every point leaves
the entire detector field unchanged.

## What the detector remembers

Use the two-field dynamics of [04](../04-core/)
on a line with no damping. An initially
compact signal centered at −9 meets a
compact detector centered at +9. The main
runs keep the coupling g=2 throughout.
See the [launch equations](PLAN.md#launch).

Compare each run with one having the same
detector but no incident signal. At fixed
time M is the distance between the two
detector profiles on x≤−2. The sensor
samples two real components at 369 sites.
In this norm an error of less than M/2
permits perfect identification of these
two known inputs. A single projection
along their difference suffices with
calibration. This needs a phase reference
and a shared observation time.

| Signal | Probe amplitude b | Record at time 18 | Record at time 20 |
| --- | ---: | ---: | ---: |
| Phase | 1/16 | .00002086122 | .00001798269 |
| Phase | 1/32 | .00000262962 | .00000224491 |
| Phase | 1/64 | .00000033020 | .00000028168 |
| Amplitude | 1/16 | .00123192940 | .00172715342 |
| Amplitude | 1/32 | .00060591954 | .00086572872 |
| Amplitude | 1/64 | .00030170388 | .00043316380 |

Halving the weakest two probe strengths
reduced the amplitude record by factors
2.008 and 1.999. The phase record fell by
factors **7.964 and 7.970**. The probe
changed the outgoing signal too. After
subtracting the response of the empty
reference, this change fell by factors
between 3.991 and 4.007 for both signals.
The [measurements](tests.csv) use fixed
launches. These ratios need not hold
when time varies with b.

### How far apart?

Write U for the difference of the signal
field with and without an incident signal,
both with the same detector. The normalized
overlap of |U|² with |v|² fell below .009
of its time-10 value at both late times
in every case. The tails still interact.
For example at b=1/64 and time 20 the
ratio g‖(1−|u|²)v‖/‖v‖ was .0004578
for phase and .0192786 for amplitude.

We challenged continued writing by turning
off the coupling at time 16 for the
weakest and strongest probes. In all eight
late comparisons the record exceeded 75%
of its unswitched value. Some got larger.
For example at b=1/64 the phase record
at 20 went from .00000028168 to
.00000034680. Thus a detector can retain
information after interaction stops, and
the unswitched record can still evolve
through a residual interaction. This test
does not establish indefinite storage.

## Why a phase pulse costs two extra powers of b

A pure phase profile traveling at speed
one is an exact solution of the uncoupled
signal equation, as in [56](../56-interference/).
Its length is one everywhere. The detector
sees the signal only through |u|². At first
order in b it therefore encounters the same
medium as for an empty launch. For the
amplitude pulse |u|² already varies before
the detector arrives.

Here is a fixed-time estimate. Denote the
unprobed solution by u₀. For the phase
and empty backgrounds expand

    u = u₀ + b²A + O(b⁴),
    v = bV + b³B + O(b⁵).

Changing the sign of b preserves u and
negates v. At first order V solves the
same free massive equation for both. The
probe changes u through −g|v|²u at order
b². Feeding that change back into the
probe force costs another factor b.
Subtracting the empty reference gives

    v−v_empty = b³W + O(b⁵),    W = B−B_empty.

The [coefficient equations](PLAN.md#why-the-powers-might-differ)
follow by substitution. The cubic
detector self-force cancels at this order.

For completeness, these remainder orders
can be bounded on any fixed finite interval.
In one dimension the forced wave solution
with zero initial data is half the integral
of its source over the backward cone.
The linear coefficient equations have
bounded solutions on such an interval by
iteration of this formula. Take B solving

    B_tt = B_xx−B−2g Re(conj(u₀) A)V−16|V|²V

with zero initial data. The two truncated
expansions have residuals O(b⁴) and O(b⁵).
The nonlinearities are locally Lipschitz
on a fixed bounded neighborhood of these
profiles. The cone estimate for the sum
of the two errors gives a constant times
b⁴ plus a constant times the integral of
that sum up to the current time. Grönwall's
bound keeps both errors O(b⁴), so for
small b they stay in that neighborhood.
In the detector equation the coefficient
of the signal error is itself O(b), since
it multiplies v. Applying the estimate
again to the detector gives O(b⁵).

This proves the orders of the remainders.
Whether the leading record vanishes
depends on the launch and observation.
We separately integrated the coefficient
equations. At b=1/64 the entire measured
profile difference divided by b³ agreed
with W on the left to **1.46% at time 18**
and **1.98% at time 20** in relative
norm. No scale or phase was fitted.

### Exact blindness to handedness

Conjugate u and its velocity at launch.
Every coefficient multiplying u is real.
The only dependence of the v equation on
u is through |u|². Thus the conjugated
signal and unchanged detector solve the
new problem. Uniqueness gives the same v
and v_t everywhere, for any common probe
and any observation time. This symmetry
is exact. The numerical [controls](controls.csv)
tested both fields and both velocities.
With g=0 the detector recorded neither
kind of signal.

## Numerical verification

The [driver](packets.py) propagates the
linear wave exactly on each Fourier mode.
It composes three symmetric nonlinear
kick and wave steps for fourth order
in time. The [checker](check.py) uses
twelfth-order centered differences and
fourth-order Runge–Kutta. It also solves
the separate coefficient equations.

| Method | Sites | Steps per unit time | Largest fine-grid relative energy error |
| --- | --- | --- | ---: |
| Fourier | 768, 1536 | 64, 128 | below 3.77·10⁻¹⁰ |
| Differences | 1536, 2304 | 128, 256 | below 1.43·10⁻¹⁰ |

We include work at the optional switch.
On both fine grids the outer disturbance
at |x|≥40 was below 3·10⁻¹³, the exact
traveler error below 1.3·10⁻¹⁰, and the
conjugation error below 1.4·10⁻¹². These
checks include velocities. The largest
reported refinement change divided by
its [tolerance](PLAN.md#numerical-checks)
was below .0013. The independent comparison
with rounded tables used less than .137
of its tolerance, allowing half a final
unit for rounding. All predictions passed.
The rate estimates for the actual pulses
are numerical evidence.

    python run.py 551
    python -B experiments/551-packets/check.py --details
