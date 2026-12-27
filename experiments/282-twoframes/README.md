# 282 · Waiting for the perfect second snapshot cannot work

**After an initial image with equal intensities, every possible
time for the next image can still hide different winding
magnitudes.** Both waves have at least three occupied Fourier
modes. Both polygons avoid zero, including along every edge.
This works at any twist and every ring length n≥3.

Use the known evolution and exact labelled site intensities of
[280](../280-snapshots/). Choose the second time however you like
from the first image. The ambiguous pair can depend on that time.
At nonresonant twists the three-frame guarantee in 280 is therefore
sharp for a deterministic protocol starting at time zero, even
for the simpler task of finding |W|.

## How the ambiguity survives

At any time every pure Fourier mode gives uniform intensities.
Modes 0 and 1 would make an immediate example with different
windings, except that the question requires **at least three
modes** in each wave.

Start at two pure modes and perturb the site phases. The initial
intensities stay uniform. The response of the second frame to
a phase perturbation can vanish at some spatial harmonics. The
[proof](PLAN.md#at-n5-except-six) picks the two modes so they
never both miss the same harmonic. This lets us vary both waves
while keeping their second images exactly equal. Both waves pick
up Fourier amplitudes on either side of their original mode.
Their different turn magnitudes survive the perturbation.

At five sites one test makes the first wave blind to harmonics
1 and 4 while the second is blind to 2 and 3. Each response is
singular. Comparing the two responses still covers every
nonconstant harmonic. The exact equality for the perturbed
waves follows by the implicit function theorem.

## A four-site case to check by hand

Three and six sites have a separate argument, using repetition
from three to six. Four sites require a special check at times
when both pure-mode tests fail.

Take zero twist and t=π/4. After removing a common phase the
four multipliers in Fourier coordinates are (i,1,−i,1).
For a=γ or π−γ, where cos γ=4/5 and sin γ=3/5, start with

    (1, 1, exp(ia), exp(−ia))

and multiply site j by iʲ. Divide all four amplitudes by two.
One polygon winds once, the other zero times. The initial
intensities are uniform. Removing the modulation after evolution
shifts the four Fourier multipliers to (1,−i,1,i). Now the
second intensities, up to a known fixed permutation, are

    (cos²a, cos²a, 1+sin²a, 1+sin²a)/4.

The two values of a therefore give exactly the same two lists.
The [four-site proof](PLAN.md#four-sites-when-the-two-derivatives-fail)
checks the other singular times too.

## Tests

An early hand calculation with γ=π/3 illustrated why the winding
must be checked again after modulation. The turns became +1 and
−1, losing the desired distinction in magnitude. This failure
was kept as a negative control.

Both implementations verified all 171 [derivative cases](branches.csv)
and 308 [controls](controls.csv), including that negative control.
The first and second masks use bit h for a missing harmonic h.
The first test family made both individual derivatives singular
at every tested length. [twoframes.py](twoframes.py) used roots
of unity. [check.py](check.py) recomputed the masks by recurrences
for real cosines and checked the four-site examples by direct
propagation. These tests challenge the proof's assumptions.
They do not quantify tolerance to noise.
