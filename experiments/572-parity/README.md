# 572 · A third sign needs a phase reference

**One signed reading of the receiver
gave the product of all three signs on
28/28 held-out localized launches.**
Shifting the incoming pulse by just
1/8 reduced the score to 8/16. Intensity
alone cannot reveal the third sign,
even with perfect instruments.

## Where the signs enter

Keep the three waves and fixed couplings
of [570](../570-corridor/). Two input
signs σ and ρ affect the carrier v.
Give the receiver C its own sign τ. Use
two preparations.

* **Uniform phase.** Multiply the blank
  receiver by iτ. All coefficients in
  its force are real and depend on C
  through its intensity. The result is
  exactly iτ times the original solution
  at every time. This case supplies the
  third sign as a global phase factor.
* **Moving pulse.** Start C with phase
  .6τ f(x+54) and velocity −C_x. Its
  initial disturbance is confined to
  [−62,−46], apart from the other two
  inputs. Without interaction this phase
  moves right at speed one. It meets
  the left-moving carrier in the receiver
  region. Read at 32 when the center of
  the free pulse would be at −22.

In both cases switching τ conjugates
C and C_t. The other fields, including
their velocities, are unchanged. This
follows by substituting the conjugate
into the equations and using uniqueness.
All intensity histories are therefore
identical for each pair of τ values,
while the target σρτ changes sign.
With an independent fair τ, no
intensity-only measurement can exceed
50% success. The check includes 44
such pairs. Simultaneous reversal of σ
and ρ leaves the target unchanged.

## What the signed reader measures

Use 129 samples across [−30,−14] in
one quadrature, the imaginary part of
C relative to a fixed phase reference.
Multiply by stored weights, add and
report the sign of the sum. No reading
of σ,ρ,τ enters this comparison.
Conjugation reverses the output, so
it suffices to train the rule for τ=+1.

For each preparation, calculate the
free incoming field B at time 32 for
τ=+1. The [simple reader](PLAN.md#signed-linear-readers)
uses weights perpendicular to Im B.
The second also excludes Re B and the
spatial derivative of Im B. In each
case use two known launches to fix
the weights. Project their Im C away
from the excluded directions, normalize
each profile, subtract opposite from
matching and normalize once more.

Calibration uses a model of the input
and a pair of labeled outputs. There
is no decoding or feedback during
propagation. The physical setup still
needs a reference phase, timing, 129
spatial measurements and the signed
weighted sum.

## Attempts to break the reader

These are the [observed counts](tests.csv).
Each nominal set excludes the whole
calibration setting and its symmetry
copies. The angular errors apply only
to the measurement, with weights fixed.

| Preparation and error | Simple | Extra exclusions |
| --- | ---: | ---: |
| Uniform, with 0° or either 1° error | 28/28 | 28/28 |
| Moving, nominal | 28/28 | 28/28 |
| Moving, −1° | 14/28 | 28/28 |
| Moving, +1° | 14/28 | 28/28 |
| Moving, spatial shift ±.125, nominal phase | 8/16 | 8/16 |

The shifted test varies the position
of the third input, keeping the reader
fixed. Each launch has a paired τ
reversal. With exact phase those two
answers are related by symmetry and
provide one independent sign test.

### Why the extra exclusions help only sometimes

A phase error φ measures

    cos φ Im C + sin φ Re C.

Even a small fraction of the large real
background can overwhelm the effect
from the carrier. The second reader
removes both quadratures of the nominal
free pulse. It cancels that background
for every φ. A phase error can still
rotate the smaller interaction signal
into a different direction.

For a spatial error δ the shift also
introduces a derivative term. The
second reader cancels the first-order
change of Im B. Higher terms remain,
and the actual interaction changes too.
Here is the positive-sign calibration
launch with b=1/28. Divide the signed
reading by b² for display.

| Change | Simple | Extra exclusions |
| --- | ---: | ---: |
| None | .001238 | .000775 |
| Phase +1° | −9.495302 | .001220 |
| Position +.125 | −18.591023 | −.888279 |
| Position +.125, analytic free C | −18.593379 | −.889803 |

The [free-field comparison](controls.csv)
shows that even without the carrier the
shift produces a large bias. Removing
the first derivative reduces it sharply.
The remaining bias is still much larger
than the nominal reading. In raw units
the nominal reading with extra exclusions
is only about 9.9·10⁻⁷. The sign
comparison is simple. Preparing and
resolving that contrast is expensive.

## Verification and a failed refinement

The Fourier driver evolved all 88
launches at both resolutions. Maximum
relative energy drift on its finer
grid was 8.77·10⁻¹⁰. The largest
change in the scores on refinement
was below 5.97·10⁻⁷, using the
[planned scale](PLAN.md).

The first independent finite-difference
check missed the 10⁻⁵ limit. With
16 and 24 cells per unit and 192 and
256 RK4 steps per unit, the largest
score change was 2.84·10⁻⁵. The
gap from the saved table reached
1.34·10⁻⁵. The moving case subtracts
a large background, then multiplies
the residual by 1/b². That magnifies
small errors in the incoming phase.

Keep both spatial grids and the
original tolerance. Double the time
resolution for the moving pulse only,
to 384 and 512 steps per unit. The
score change fell to 1.80·10⁻⁶ and
the gap to 9.91·10⁻⁷ or less. This
improvement is consistent with
fourth-order time error. The largest
control change was 1.18·10⁻⁶ or less.
All signs agreed. The smallest
absolute score was .0003123.

To reduce replay time, the revised
check evolves 40 distinct cases with
σ=τ=+1 and ten extra symmetry checks
directly at each resolution. For the
remaining 38 it takes the solution
with ρ replaced by σρ, σ=τ=+1. It
conjugates u if the requested σ is
negative and C if τ is negative,
including the corresponding velocities.
Both substitutions leave v unchanged.
It evaluates every reader again on
these fields. Maximum relative energy
drift was 6.75·10⁻¹² or less.
