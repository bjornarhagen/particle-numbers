# 587 · An autonomous four-link chain

**A change in the input sign reached
the fourth link.** The observer v
influenced C, C drove D and D drove E.
All five waves evolved together under
fixed equations. No computer chose
the next step from a measured value.

The final response was weak. Its
ordering also reversed. Larger
accumulated activity indicated matching
signs in C and D and opposite signs in
E. Weakening the last two interactions
broke the calibrated reading in E.

## What we supplied

Use [570's](../570-corridor/) two
counterpropagating phase pulses in u
and a left-moving carrier v. All signs
refer to the two initial pulses. Set
the first sign to +1. Start C,D,E in
the vacuum at rest. The interaction
regions are disjoint and fixed before
launch.

| Fields | Center | Support | Earliest downstream response |
| --- | ---: | --- | ---: |
| u,v | 0 | [−8,8] | v present at launch |
| v,C | −22 | [−30,−14] | 15 |
| C,D | −38 | [−44,−32] | 33 |
| D,E | −52 | [−58,−46] | 47 |

We added the last two reciprocal terms
in the [potential](PLAN.md#static-couplings).
Write U_j=1−|j|². For example D has
the equation

    D_tt = D_xx + (U_D−r U_C−s U_E) D.

The new terms let a disturbance of C
excite a previously blank D, which can
also act back on C. The quadratic form
U_C²+U_D²−2r U_C U_D is nonnegative
for |r|≤1. The same holds for the
last region. Together with 570's
square completion and disjoint masks
this bounds the potential below by
zero. Geometry, strengths, initial
velocities and the energy already
in the launch are resources.

### Why the order of arrival is fixed

The carrier v starts inside [1,17].
Its force is proportional to v, so
in the continuum its left front cannot
pass 1−t. C starts blank and can
first be driven at the right edge
of its mask at x=−14. The speed-one
bound continues through C into D
and through D into E. The center
arrival limits are 23,39,53. Those
are lower bounds. A measurable signal
may arrive much later. The entire
disturbance stays within |x|≤17+t
through t=76, short of the periodic
seam at 96.

The u field itself can reach the other
regions. Only v connects it to C.
With g=0 the carrier still drove the
receivers, but both input signs gave
the same response. Removing any other
link left every receiver beyond it
in the vacuum. These [controls](controls.csv)
test the possible shortcuts. A static
mask can transmit in either direction.
Observing one direction first does
not make a one-way device.

## How much of the distinction reached E?

Measure I_j=(1−|j|²)/b² over the
support of each incoming interaction.
The amplitude b=1/n is known from
the preparation. On the sampled
space-time window through t=76,
activity A is the integral of I_j².
Contrast J is the norm of the difference
between the two I_j profiles. The
profiles come from separate launches.
Only activity can be used directly
as a reading on one launch.

| Base case | A matching | A opposite | J |
| --- | ---: | ---: | ---: |
| C | 6.607573 | 5.349893 | .853777 |
| D | .079066 | .051549 | .338407 |
| E | .001115 | .002001 | .066524 |

The last contrast was about 7.8%
of the first. In raw intensity units
it was .0001663. A worst-case additive
error in the final profile of norm
less than half that gap suffices for
a comparison with two known templates.
The templates themselves would require
calibration and storage. This argument
assumes the same input settings and
spatial and temporal sampling.

For a cheaper test compare the activity
in each stage to its two calibration
values. The [frozen rule](PLAN.md#forecasts)
chooses the nearer one.

| Change from calibration | J in E | C correct | D correct | E correct |
| --- | ---: | ---: | ---: | ---: |
| n=28 | .070300 | 2/2 | 2/2 | 2/2 |
| Shift and amplitudes | .067336 | 2/2 | 2/2 | 2/2 |
| Coupling .5 | .036840 | 2/2 | 2/2 | 1/2 |

At weaker coupling the E activities
were .000343 and .000641. Both lie
below the base threshold .001558.
The contrast remained positive. The
error came from the calibration.
The sign reversal of the ordering
is a property of these finite windows.
It may depend on arrival time and
dispersion. This test supplies no
automatic correction mechanism or
asymptotic transmission rate.

### What is doing the computation?

The last reading uses a known b,
a time window, many spatial samples,
an accumulator and two calibration
values. The intermediate fields use
none of those rules. The distinction
between a physical state carrying
history and a trained final measurement
also matters in [physical reservoir
computing](https://iopscience.iop.org/article/10.35848/1347-4065/ab8d4f).
[Hughes et al.](https://arxiv.org/abs/1904.12831)
show how wave dynamics can realize
recurrent computation. Our comparison
tests transmission of one binary
distinction on a small set of launches.

## Where the energy and momentum go

Let e be the total energy density,
including the link potential, and
p=−Re Σ y_t* y_x. Differentiating and
using the field equations gives

    e_t = −p_x
    p_t = −∂x [½ Σ (|y_t|²+|y_x|²) − V]
          −∂x(explicit) V.

The last term differentiates only the
masks, keeping the fields fixed. Thus
the ring energy stays constant. Field
momentum can change by the integrated
force of the static environment. The
model treats that environment as
fixed and omits its recoil.
We also compare the change of ∫φe
to the integral over time of ∫φ′ p
with the [planned local window](PLAN.md#accounting).

At the base launch the initial energy
was .699549155 and momentum −.075462994.
For matching signs at 76 momentum was
−.075738463, after an impulse of
−.000275469. The [energy ledger](tests.csv)
at that time gives, in units of 10⁻¹⁰,

| u | v | C | D | E | Links |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6697650464 | 297840606 | 547 | 369 | 36 | −467 |

The small free energy in E and its
accumulated intensity are different
observables. Since the interactions
stay on, free energy in any one field
can still change.

## Independent checks

The [Fourier driver](cascade.py)
evolves five complex waves. The
[replay](check.py) uses seven real
components with v scaled by 1/b and
the three receiver displacements from
vacuum scaled by 1/b². Both used
8 and 16 cells per unit. The largest
changes on refinement were below
3.7·10⁻⁷ and the finer replay agreed
with saved readings within 1.2·10⁻⁷
on the [planned scale](PLAN.md#tables-and-verification).
Every classification agreed.

On both finer grids the maximum
relative energy drift was below
9·10⁻¹⁰. Momentum and local flux
balances held within 2.5·10⁻⁹.
Using a time step of 1/4 for the
integrals instead of 1/8 changed
them by less than 3.3·10⁻⁸.
Premature scaled responses stayed
below 3.2·10⁻¹². These checks give
numerical evidence for the contrasts.
The arrival bounds themselves follow
from the continuum equations.

    python run.py 587
    python -B experiments/587-cascade/check.py --details
