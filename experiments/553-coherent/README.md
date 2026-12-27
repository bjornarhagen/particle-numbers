# 553 · A single classical launch hides two complementary fringes

**The unsorted contrast fell to about 1%
while two groups of spatial modes each
kept 100% contrast.** The launch on each
arm was a single smooth wave with a
detector field. We did not vary the
initial conditions between measurements.

The total interference disappears when
the powers in the two groups balance.
We saw the signed contrast change sign
on two independent grids in each of two
solvers. The cancellation condition follows
from a symmetry. Reaching it with these
launches is a numerical finding.

## Where the fringes are hiding

Use two separate rings for the arms. Both
signals start at u=exp(ix) with velocity
iu. Their detector envelopes are .38 plus
or minus .32 cos(x/R). The equations of
[04](../04-core/) make each signal's
acceleration depend on the local detector
intensity. Spatial variation therefore
enters the signal even though both signals
start with the same uniform intensity.

Let S shift a profile by half a ring.
The radii 12 and 24 are even integers, so
exp(ix) is unchanged by S. The initial
fields and velocities in arm B are the
shifted versions in arm A. Translation
symmetry and uniqueness preserve this
relation. Write

    u_A = E + O,    u_B = S u_A = E − O,
    E = (u_A + S u_A)/2,    O = (u_A − S u_A)/2.

The even harmonics E are the same on both
arms. The odd harmonics O are opposite.
Their inner product vanishes because a
half-turn changes its sign without
changing the integral. Call w the
fraction of signal brightness in E.

At relative phase φ the + port is the
sum of the two arms divided by √2. The
− port uses the difference. Each entry
below is its share of total brightness.

| Group | + port | − port |
| --- | --- | --- |
| Even | w(1+cos φ)/2 | w(1−cos φ)/2 |
| Odd | (1−w)(1−cos φ)/2 | (1−w)(1+cos φ)/2 |

The signed contrast C=2w−1 is real. Its
magnitude is the unsorted visibility.
The two groups have opposite fringes of
unit visibility whenever both are nonempty.
We can separate them using only the
signal profiles. This operation requires
coherent addition of fields half a ring
apart, or equivalently Fourier analysis.
Brightness at one point alone does not
implement it.

### An exact match with one quantum scan

For C≥0 set θ_eff=arccos C. Then
w=cos²(θ_eff/2). The table coincides
exactly with [544's joint port and Z
probabilities](../544-eraser/README.md#which-reading-makes-the-fringes-visible).
For C<0 exchange the group labels and
use arccos |C|, or extend θ_eff beyond
π/2. This is a translation between
observed weights. It does not predict
θ_eff from g alone.

The classical entries are concurrent
intensities in subspaces of one field.
The two-mode projector sorts the signal
itself. A separate detector need never
read a path, and the equations never
generate an exclusive single-particle
outcome. This agreement with a particular
scan leaves those issues entirely open.

## Numerical crossing

Both radii gave the first sign change
between times **7.625 and 7.6875**.

| Radius | C at 7.625 | C at 7.6875 | Even fraction at 7.625 |
| ---: | ---: | ---: | ---: |
| 12 | .0039007 | −.0189163 | .5019503 |
| 24 | .0103211 | −.0125715 | .5051606 |

At both radii the smallest sampled
visibility occurred at 7.625. By
continuity, opposite signs in the exact
solution would force a zero between
samples. The grid checks supply strong
evidence for those signs without a
rigorous bound on the continuum error.

## Can the detector itself sort the signal?

At each site we used the fraction p of
the local detector intensity on arm A.
Split each signal intensity I between pI
and (1−p)I, then sum separately over all
sites. A half-turn exchanges p and 1−p.
The two groups have equal brightness and
conjugate complex contrasts. Their
imaginary parts can cancel in the sum.

At radius 24 the first sampled visibility
below .03 was .0103211 at time 7.625.
Each detector-weighted group then had
visibility **.547086**. At radius 12
the first such time was 7.5625 and the
groups reached .566287.

This procedure pairs detector and signal
data at the same locations. A single
detector number multiplying the whole
unsorted signal leaves its contrast
unchanged whenever the weight is nonzero.
Moreover a fixed deterministic detector
on an identical repeated launch gives
the same answer every time. To see the
above grouping we had to resolve spatial
variation and keep the site correspondence.
The joint sorter is a different measurement
from separate local readings in [547](../547-settings/).

## Controls and checks

* Uncoupled rings and identical detector
  profiles both retained full unsorted
  visibility.
* An extra π/4 shift of the second
  detector broke the half-turn relation.
  The largest discrepancy between the
  odd contribution and minus its power
  fraction was .333557. A sign change
  in the real part alone no longer
  implies a zero of the complex contrast.
* With a spatially constant initial
  detector rotation speed the first
  crossing moved to between 8.6875 and
  8.75. The smallest sampled visibility
  was .0015804 at 9.125. A programmed
  speed variation was unnecessary.

The [driver](coherent.py) uses the Fourier
steps of [551](../551-packets/) at 64R
then 128R sites with 64 then 128 steps
per unit time. It projects by a real-space
shift. The [checker](check.py) uses the
finite difference equations at 96R and
192R sites and 128 then 256 steps per
unit time. It separates Fourier bins
and reconstructs the first harmonic
from 16 port settings.

The largest change under refinement was
below 1.53·10⁻⁶, the largest independent
difference from rounded output below
1.30·10⁻⁷ and the largest observed energy
or charge drift in mean density below
1.41·10⁻⁷. All [planned tests](PLAN.md)
passed across the 450 [main](tests.csv)
and 900 [control](controls.csv) rows.

    python run.py 553
    python -B experiments/553-coherent/check.py --details
