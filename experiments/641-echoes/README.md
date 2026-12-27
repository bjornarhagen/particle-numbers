# 641 · A passive echo can supply the third pulse

**We can replace the program that
reads Y and schedules a third pulse
with a reflecting joint.** Part of
the outgoing wave comes back. Its
delay comes from distance, its size
from the joint. Blocking the return
hurts the comparison, even with the
same launch energy.

This is a new classical model. We
kept the receiver in
[632](../632-contrast/) and changed
the sources. We supplied the first
interval by placing the pulses, chose
the joint for the proposed 1/32 power
ratio, and supplied the rule for
reading the result. Nothing trains
or selects those settings.

## The program that is left

    prepare C=1, C′=0 and two incoming waves
    let both strings and C interact continuously
    measure the energy E of C at a chosen time
    R = sqrt(E/2) / (.01 h)
    if R < .5 return unchanged
    if R > 1 return decrease
    otherwise return increase

Exact ties count as errors. The
decoder gets the receiver energy
and known pulse width h. Only the
test harness knows the intended
answer s. Set X=Y−s, so that
s=+1 means Y increased. The powers
of the fresh pulses scale with X,Y.

## Apparatus

Use two ideal semi-infinite strings.
Each has density and tension one
near C, wave speed one and a massless
endpoint with displacement b at x=0.
The receiver has unit mass. Its
potential plus the two links is

    (1−C²)²/4 + C²(b₁²+b₂²).

The incoming and outgoing parts of
each near string are f(t+x), g(t−x).
At the endpoint force balance gives
f′−g′=2C²b. Since b=f+g,

    b′=2f′−2C²b,
    C″=(1−C²−2Σ b²)C.

At distance L=D/2 on the second
string both tension and density
change to Z=(1−r)/(1+r). Speed stays
one. Assume a fixed support for the
static tension difference, free of
transverse work. Continuity of
displacement and transverse force
(tension times slope) gives the
following scattering matrix in
coordinates scaled by √impedance.

    outgoing near     [ r   a ]    incoming near
                   =  [       ] ×
    outgoing far      [ a  −r ]    incoming far

    r=(1−Z)/(1+Z),   a=2√Z/(1+Z)=√(1−r²).

The columns are orthonormal. No
energy source is needed at the joint.
The [string junction derivation](https://fisicaondemusica.unimore.it/Trasmissione_e_riflessione_en.html)
uses equal tension and different speed.
Here the force condition accounts
for unequal tensions. For related
oscillator and string systems see
[Olver and Sheils](https://www.aimsciences.org/article/doi/10.3934/jgm.2019013).
Their coupling and medium differ.

Take p(u)=√(8/3) sin²(πu) on [0,1]
and zero elsewhere. Write

    A(z,t)=√(.01z) p(t/h)/2.

At time zero launch a left-moving
wave A(X,x) on the first string and
A(Y,x−d)/a in normalized coordinates
on the far part of the second. The
velocity is the spatial derivative
in these units. All other waves
start at zero. Even in the controls
d>L, so the second launch occupies
[d,d+h] beyond the step. Hence

    f₁(t)=A(X,t)
    f₂(t)=A(Y,t−d)+r g₂(t−D).

This includes the outgoing tail.
There is no command to copy a pulse,
discard the tail or detach a source.
The [plan](PLAN.md) records predictions
before simulation. The nominal setup
uses d=D=T=π/√2, r=1/√32. We read
at d+D+h+τ for τ=0,1/8,1/2, before
any second echo. This is a passive
observation of the calculated state.
A physical transducer was not modeled.

## Why a reflection works

Set q=b−2f=g−f. Then q′=−2C²(q+2f).
On any fixed time window the fresh
pulses have integrated absolute
displacement O(h). The integrating
factor for q gives q=O(h) as long
as C is bounded. By induction over
the finitely many delays the same
estimate holds for reflected tails.
Replacing b by twice the ideal
incident train makes O(h²) error
in its integrated square. Here
∫p²=1. The integrated squared drive
is O(h), so the receiver starting
at equilibrium stays O(h) from it
by continuous dependence, closing
the boundedness assumption for
small h.

Thus at leading order C−1 is an
ordinary linear oscillator of
frequency Ω=√2. Its three velocity
impulses are −2·.01h times X, Y,
r²Y. Rotating these contributions
through their elapsed phases gives

    R → |r²Y + exp(iΩD) (Y + X exp(iΩd))|.

At nominal timing this is |Y/32−s|.
Phase reversal at each half-period
does the subtraction. This result
also predicts insensitivity to the
sign of r only in the limit. The
two finite-width scores differed by
up to .000256 at h=1/512 and .00372
at h=1/32. [645](../645-persistence/)
studies uniform bounds and later echoes.

## Finite tests and failures

Each width uses seven fresh Y values
and all three labels at each Y.
Each triple below reads the same 21
trajectories at three times. Rows
are deterministic paired tests.
The error budget means an adversary
can change R by at most .01.

| h | Correct at the three times | Correct with budget | Max gap to limit | Max movement after first read |
|---|---|---|---:|---:|
| 1/512 | 21,21,21 | 21,21,21 | .00443 | .00241 |
| 1/128 | 21,21,21 | 21,21,21 | .0171 | .00951 |
| 1/32 | 21,21,21 | 21,21,21 | .0591 | .0350 |
| 1/8 | 21,20,20 | 20,20,20 | .1893 | .0981 |

At h=1/8 the unchanged Y=11.875
case moved from .4878 to .5293 to
.5603. Even if every first answer
is correct, treating E as frozen
would hide this failure.

| Intervention at h=1/512 | Correct | Correct with budget |
|---|---|---|
| Block return, fix transmitted Y | 14,14,14 | 7,7,7 |
| Block return, fix launch cost | 7,7,7 | 7,7,7 |
| Reverse reflection sign | 21,21,21 | 21,21,21 |
| Remove X | 7,7,7 | 7,7,7 |
| Rotate X among labels | 0,0,0 | 0,0,0 |
| d−.02 | 21,20,20 | 20,20,20 |
| d+.02 | 21,21,21 | 21,20,20 |
| d+.4 | 7,7,7 | 7,7,7 |
| D−.4 or D+.4, each | 21,21,21 | 21,21,21 |

The first interval aligns two large
terms. The second aligns their small
residual and the echo. This explains
the timing asymmetry. With the return
blocked and fixed Y, the limiting
scores of both nonzero labels are
exactly on the upper cut. Apparent
success can depend on tiny corrections.
The [controls](controls.csv) also
include h=1/32. The [main table](tests.csv)
includes the energy accounts.

## Energy and precision

For a uniform string the wave energy
per length is half the sum of squared
time and space derivatives in normalized
coordinates. The pulse cost per input
unit is K=.01π²/(3h), since
∫p′²=4π²/3. Launch costs K(X+Y/a²).
The joint rejects KYr²/a². Keeping
the launch cost when blocking sends
32Y/31 to the receiver instead.
The incident and outgoing pulses at
the joint do not overlap on the
first pass since h<D.

Let Gᵢ(t)=∫₀ᵗ gᵢ′². Directly,

    E=C′²/2+(1−C²)²/4
    link=C²Σ b²
    (E+link)′=Σ(f′²−g′²).

At each reading the energy balance is

    launch = rejected + G₁(t) + G₂(t)
             − r²G₂(t−D) + E + link.

Subtract the part already returned
to avoid charging it twice. The
remaining G₂ term covers traveling
waves on both sides of the joint.
At h=1/512 nominal launches cost
128.64 to 423.35. E at R=1 is only
2(.01h)² ≈ 7.63·10⁻¹⁰. The ±.01
budget is in normalized score. It
means measuring √(2E) to within
3.91·10⁻⁷ at that width. Shortening
h raises launch energy as 1/h and
shrinks the allowed absolute error
in √(2E) proportionally to h. It
also raises peak slopes. Ideal linear
strings at arbitrarily large slopes
are a mathematical assumption.

## Independent numerical checks

The [driver](echoes.py) integrates
C−1, C′, q₁, q₂ and both outgoing
energies by fourth-order Runge–Kutta.
It takes 96 then 192 steps per pulse
and at least as many per unit time
between pulses. The [checker](check.py)
uses C and the two endpoint
displacements directly. It rebuilds
transmission from Z and compares E
to raw energy thresholds. It uses
modified midpoint with 2,4,6,8
substeps and extrapolation to zero
squared substep, at rates 10 and 20.

Both align support edges. During
the echo, both re-integrate the
state from time d in tandem with
the current state. That past solution
only drives the present. The first
method reconstructs displacement and
slope of the returning wave. The
second needs its slope only. This
replay saves implementation of a
history interpolator. Both programs
assume the same ideal string reduction.

All 1,512 decisions agreed. Maximum
absolute differences were below
1.53·10⁻⁸ on driver refinement,
7.35·10⁻⁹ on checker refinement and
1.09·10⁻⁹ between the fine runs.
Maximum relative energy discrepancy
was below 3.14·10⁻¹⁰. CSV continuous
columns use 10⁻¹² units. Scores come
from unrounded E.

    python run.py 641
    python -B experiments/641-echoes/check.py --details
