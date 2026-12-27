# 635 · A sharp limit from an unknown clock

**The same released observer can
represent an increase, no change
and a decrease.** Even its entire
free future can agree. This happens
when the interval between contacts
is sufficiently uncertain.

A single scalar distance recovers
the label when uncertainty is small
enough. Both limits are sharp as
the contact durations shrink.

## The task

Use [632](../632-contrast/)'s two
uniform contacts of duration h.
The interval between starts is d.
Assume

    Ω=√2,    d₀=π/Ω,    |d−d₀|≤ε,    d≥h.

Use intensity units δ=.01. Here
the actual intensities are δX then
δY, with 4≤Y≤12 varying continuously.
For s=−1,0,1 take X=Y−s. The free
gap lasts d−h. Only the released
observer is available. Competing
histories can have different d and Y.
All later times are relative to
release. An absolute time stamp for
both encounters would add information.

Measure

    z_h = −(C′+iΩ(C−1))/(2hδ).

For h>0 this is invertible.

## Timing theorem

For fixed ε and all sufficiently
short positive h the limits are

| Ambiguity | Critical ε | Approximate value |
|---|---|---:|
| Any pair of labels | acos(119/169)/√2 | .558319 |
| All three at once | acos(73/169)/√2 | .794887 |

Below each critical value the
corresponding ambiguity is impossible.
Above it exact overlap occurs.
The boundary case for positive h
is left open. The theorem concerns
worst-case identification.

### A scalar discriminator

At h=0 the removable limit is

    z = Y + X exp(iΩd).

Indeed the first kick is −2δX h
in velocity to leading order.
Free evolution rotates C′+iΩ(C−1)
through Ωd to that order. The second
kick adds −2δY h. The polynomial
flows are smooth near h=0 in h,Y,d
on the bounded intervals here.
The final displacement and velocity
vanish at h=0 independently of Y,d.
Dividing by h extends smoothly by
integrating their h derivatives.
This proves convergence also with
first derivatives in Y,d on compact
ranges.

Write R_s=12−s and α=ε/√2.
Then

    |z−12|² = R_s² − 4X(R_s−X) sin²((d−d₀)/√2).

For ε≤d₀ let c=cos α. Since
0<X≤R_s this gives

    R_s c ≤ |z−12| ≤ R_s.

The radii R_s are 13,12,11. The
smallest gap between adjacent
intervals is g=13c−12. This is
positive below the first critical
value using cos(2α)=2c²−1.
Choosing the nearest interval to
|z_h−12| therefore works for all
sufficiently small h. Any additional
scaled error bound strictly below
g/2 is allowed for small enough h.
The two extreme labels still cannot
overlap for 13c>11, excluding a
triple below the second critical
value. This includes d=d₀ where
z=s for every Y.

The noise budget is asymptotically
sharp. For labels a<b take the
following two launches.

* Y_a=6+a/2 and Ωd_a=π−2α
* Y_b=12 and Ωd_b=π−α

Since X_a=R_a/2, the two values of
z−12 are −R_a c exp(−iα) and
−R_b exp(−iα). For a=−1,b=0
their distance is g below the first
critical value. Errors of radius
g/2 can take both limiting states
to their midpoint. Uniform convergence
then implies that the best worst-case
noise radius in the norm

    √[(ΔC′)²+2(ΔC)²]

is hδg+o(h). This is for access to
the released state with an additive
error there.

### Exact intersections at positive h

Put x=Re z. For a label s we have
x−s=X(1+cos Ωd)≥0. Equality forces
z=s since X>0. In that degenerate
case the fresh intensity is lost.
We use only x>s in constructing
the intersections. For Im z>0,

    Y=(|z|²−s²)/(2(x−s)),
    d=arg(z−Y)/Ω.

The real Jacobian determinant of z
against (Y,d) equals Ω(x−s). This
follows from the two columns
1+exp(iΩd) and iΩX exp(iΩd).

At each critical value the two
launches above coincide in output.
For the pair use a=−1,b=0 and
for the triple use a=−1,b=1.
The explicit limiting witnesses are

| Case | z | Y₋ | Y₀ | Y₊ |
|---|---|---:|---:|---:|
| Pair | (12+60i)/13 | 11/2 | 12 | — |
| Triple | (35+44i√3)/13 | 11/2 | 541/70 | 12 |

For the triple the displayed middle
intensity comes from the inverse.
Its delay is inside the allowed
interval, since (x−0)/Y₀<96/169,
the value of 1+cos Ωd for label −1
at the boundary. All determinants
are nonzero.

Take any strictly larger width.
Reduce the imaginary part of that
target slightly while holding x
fixed. All intensities then lie
strictly inside [4,12] and the
delays remain strictly admissible.
Apply the implicit function theorem
to z_h at each launch, holding this
same perturbed target fixed. For
all sufficiently small positive h
there are exact solutions on all
branches. Their released C,C′ agree
and uniqueness gives the same free
future. This proves the two claims.

The ambiguity needs both unknowns.
At fixed Y the limiting circles
about Y have different radii.
At fixed d the difference between
two outputs is

    (s₁−s₂) + (X₁−X₂)(1+exp(iΩd)).

Its magnitude is at least
|s₁−s₂| cos α for ε≤d₀ by
projection perpendicular to the
second direction. At d=d₀ that
second term is simply zero.

### One explicit noise guarantee

For h≤.01 and h≤d≤3.1 a
conservative bound is |z_h−z|≤104h.
To prove it write u=C−1 and
W=C′+iΩu. The exact equation is

    W′=iΩW−2gIC−3u²−u³,

with g=1 on contact, zero off.
Assume |W|≤.55h until a possible
first exit. Then |u|≤.39h. On
each contact let Z denote the
initial source intensity in raw
units, so Z≤.13. The source starts
with |v|≤√.13 and |v′|<.633.
Bounds |v|≤.38, |v′|≤.65 close
by integration over h≤.01, since
|1−2C²−16I|≤3.34 under the bounds.
Consequently |I″|<2 by differentiating
I=|v|², and I′ starts at zero.
Thus |I−Z|≤h² and

    |IC−Z| ≤ h²+(.13+h²)·.39h ≤ .061h,
    |3u²+u³| ≤ .46h².

Throughout the experiment the two
constant contact forces contribute
at most .5h in norm since the two
intensities sum to at most .25.
All remaining contributions together
are bounded by

    (4·.061+3.2·.46)h² = 1.716h².

This improves .55h, proving the
assumption. At release, replacing
each constant force acting over
a contact by its leading impulse
at that contact's end adds at most
.25Ωh², by integrating the phase
difference from the endpoint.
The first endpoint precedes final
release by exactly d. Divide by
2hδ to obtain the claimed bound.

For instance ε=.25 gives g>.797
for the interval gap. At h=.001
the model error bound .104 plus a
scaled measurement error .29 is
still below g/2. In raw weighted
norm the latter allows 5.8 × 10⁻⁶.
This is a sufficient bound with
the specified clock, pulse lengths
and known upper intensity limit.

## Finite shooting tests

The [plan](PLAN.md) chose three
targets. Code 0 used 8+8i. Code 1
used the triple above with 44
replaced by 43. Code 2 used the
pair above with 60 replaced by 59.
For each code and sign we solved
for Y,d at h=j/32 in the nonlinear
equations. Here is one complete
numerical triple for code 0, h=1/8.

| Label | Y | d |
|---:|---:|---:|
| −1 | 6.556454 | .908465 |
| 0 | 7.363787 | .982573 |
| +1 | 8.248112 | 1.067326 |

These are different fresh and
training pulses. The rounded values
are for display. The [40 roots](tests.csv)
all passed the numerical residual
test. Three gave Y<4 and fell outside
the task. All were s=−1, namely
code 1 at j=16 and code 2 at j=8,16.
This rejects those particular
witnesses. It does not exclude a
different target at those durations.

In [local sensitivity checks](controls.csv)
a shift of ±.0001 in d changed z_h
by .000545 to .00145 approximately.
The same shift in Y gave .0000459
to .000181. The estimated infinity
norm of the inverse Jacobian varied
from .794 to 12.803. The targets
lie away from singular x=s. At
exact half-period timing the
limiting map cannot recover Y even
though it separates the labels.
After three further units of free
flight the scaled target discrepancy
was at most 2 × 10⁻¹² in the
rounded table.

### Verification and scope

Run `python3 delay.py` then
`python3 check.py --details` with
standard Python and the adjacent
632 folder. The [driver](delay.py)
uses damped Newton shooting with
fourth-order centered derivatives
and the complex-source RK4 solver
at 256 and 512 steps per time unit.
The [replay](check.py) solves the
intensity equations by Taylor series
at 8 and 16 steps per unit. It
differentiates in Y by complex
steps and uses the free vector
field at the second contact start
for the delay sensitivity. All
branches start from the limiting
inverse, independently of saved
values.

Absolute energy errors were below
8.6 × 10⁻¹³ and 5.5 × 10⁻¹⁴
for the driver, and 1.2 × 10⁻¹⁶
and 5.6 × 10⁻¹⁷ for replay.
Largest refinement changes were
below 6 × 10⁻⁸ and 5.9 × 10⁻¹².
Cross comparisons agreed within
4.9 × 10⁻⁸, with identical flags.
The finite examples are numerical.
Exact ambiguity at positive h follows
from the small-duration proof.

No later readout or identical
feedback rule can identify histories
that have exactly the same state.
This leaves room below the timing
limit for a physical implementation
of the reference distance. The
next question is whether another
known pulse can produce it directly
in the free observer energy.
