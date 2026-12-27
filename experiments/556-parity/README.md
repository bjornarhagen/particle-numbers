# 556 · A detector reads a sign product

**Two moving pulses and one intensity
comparison computed whether the signs
matched.** The fixed rule worked on all
36 planned small-shift trials. On larger
shifts it missed two of 24. The detector
can respond to the relation between the
signs while carrying zero information
about either one individually.

## What supplied the comparison?

[551's detector](../551-packets/) saw a
phase pulse but could never tell its
sign. Here both the signal and a reference
are pulses in the u field. Put one on
the left and one on the right. They start
apart and travel toward each other. Their
initial signs σ and ρ are the inputs.
A second field v approaches from the
right. Its initial data do not depend on
the inputs.

Write u=A exp(iα) where A>0. The field
equation gives

    A_tt−A_xx = A(α_t²−α_x²) + (1−A²−g|v|²)A.

A single free phase pulse at speed one
has α_t²=α_x². Insert the two free
traveling angles α=L(x−t)+R(x+t).
The first bracket becomes −4L′R′, which
changes sign with σρ. Once the packets
overlap, the radial dynamics can therefore
distinguish the inputs. The actual waves
then depart from free travel. The full
simulation includes that response and
its effect on the v field. This is
the same cross term as in [56](../56-interference/).

Conjugating u and u_t leaves the force on
v unchanged. Thus reversing both signs
leaves **all** detector observations
unchanged, including v_t. There are at
most two possible detector records at
each fixed setting. If σ and ρ are fair
and independent, conditioning on either
sign leaves the same equally weighted
pair of records. No detector-only method
can beat guessing either individual sign.
Supplying a known reference sign changes
that question.

## What we measured

The [calibration](PLAN.md#one-site-calibration)
used the two launches with σ=+1, b=1/16
and no spatial shift. Of 369 sites on
the left, site 317 at x=−8.375 gave the
largest intensity separation at t=20.
The two intensities divided by b² were
.5283901 for matching signs and .5924176
for opposite signs. The resulting rule
used their midpoint.

    I = |v(−8.375,20)|² / b²
    Return +1 if I ≤ .56040382394, −1 otherwise.

The computation uses the unrounded midpoint.
It needs one timed reading after calibration,
known probe strength b, controlled launches
and a known site. Raw intensity errors must
shrink like b² for the same normalized
error allowance. There is no readout of
the detector's phase.

| First pulse shift | Correct of 12 | Smallest signed margin in I |
| ---: | ---: | ---: |
| −1 | 12 | .020671 |
| −.25 | 12 | .016250 |
| 0 | 12 | .013520 |
| +.25 | 12 | .010274 |
| +1 | 10 | −.001880 |

Of the 36 small-shift trials, two set the
rule and two are their conjugate copies.
The other 32 are 16 new sign-product and
launch combinations plus their copies.
The [data](tests.csv) test one gate in a
simulated field. They provide no test of
reset, fan-out or chaining gates, and no
speed advantage over multiplying two signs.

### Why the larger shift broke the rule

At the weakest b=1/64, the two equal-sign
cases are conjugates. Their normalized
intensity rose from .5468842 at shift 0
to .5622838 at shift +1, crossing the
threshold. The opposite signs still gave
.6241804. The two possible intensities
remained well separated at that setting.
The threshold had failed to transfer.

After seeing the whole grid, the largest
matching value was .5622838 and the
smallest opposite one was .5867839.
A threshold of .57453 would separate
these rows. That is a retrospective fit,
with no new predictive evidence here.

## Weaker probes and controls

With the reference moving toward the
signal, halving b from 1/32 to 1/64
at zero shift reduced the detector-field
difference by a factor of 2.079 and its
intensity difference by 3.962. Both are
norms over the left window. For fixed
time, write W=v/b. The W equation has
coefficient g(1−|u|²)−1−16b²|W|² and
the signal now feels −gb²|W|²u. We can
continue these equations to b=0 with the
same initial W. The resulting signed
intensity difference had norm .0946091.
The b=1/64 normalized profile agreed to
2.45% in relative norm.

Without the reference or without coupling
the detector could not distinguish products.
When the two pulses moved in the same
direction, their sum was again a free
traveling angle in the b=0 limit. The
residual intensity difference in that
calculation was below 8·10⁻¹⁴. At b=1/64
it was .000324 times the approaching
case. These [controls](controls.csv)
support the role of the encounter.

## Checks

The [driver](parity.py) uses [551's
Fourier method](../551-packets/) at
768 and 1536 sites. The [checker](check.py)
propagates the rescaled fields at 1536
and 2304 sites by centered differences.
Both resolve the two signs at each input
independently. The largest observed
relative energy drift was below 1.18·10⁻⁸.
Boundary and sign-reversal errors were
below 2·10⁻¹². The largest refinement
change was below 4.31·10⁻⁸. Comparison
against the saved values differed by
less than 5.1·10⁻⁸. Both solvers chose
the same site and all the same signs.

    python run.py 556
    python -B experiments/556-parity/check.py --details
