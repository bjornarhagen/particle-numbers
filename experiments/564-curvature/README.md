# 564 · Three readings on one detector

**The shape of the detector gave the
right answer at all 1,440 readings while
the interaction stayed on.** With the
interaction off for the last four time
units the same rule fell to 720/1,440.
It always answered “opposite signs.”
We had predicted at least 90% correct
at the center after switching. The
actual result there was 48/96.

## Does the shape help?

[560](../560-reference/) compared two
intensities at different times. An error
in the final location or timing could
make the two sign products give the
same reading. Try measuring the shape
instead. Use three equally spaced
detector intensities L,M,R at one time
with M in the middle. Return matching
signs when

    L + R ≥ 1.933 M.

With M>0 this is equivalent to checking
whether C=(2M−L−R)/M is at most .067.
The constant and linear parts of a
smooth intensity I cancel in the
numerator. To leading order for small
spacing h, C=−h² I″/I. Our [forecast](PLAN.md)
used this approximation to transfer a
threshold from h=.125 in 560 to h=.5.
The numerical evolution then tested the
actual three readings.

We varied the pulse amplitudes, shift
of the first pulse and detector strength
on a new grid. A launch had two signs.
Changing both conjugates u and leaves
the detector unchanged. The 96 runs
include 48 such pairs. Each run gives
15 correlated readouts, moving the
whole bar up to .125 in position and
time. No initial detector measurement
is needed in the new rule.

| Final interaction | Old rule from 560 | New rule | Largest C for equal signs | Smallest C for opposite signs |
| --- | ---: | ---: | ---: | ---: |
| Continued | 1360/1440 | 1440/1440 | .057512 | .087369 |
| Stopped at 16 | 592/1440 | 720/1440 | .133808 | .093879 |

The perfect result is specific to the
tested grid. It held under the planned
uncertainty in the three intensity
readings. At unit gain, each reading
could independently vary by ±.1% and
an additional ±10⁻⁷ in absolute units.
With S=L+R+1.933M the least signed
margin is

    σρ(L+R−1.933M) − .001 S − 3.933·10⁻⁷.

The smallest relative gain allowance
with no additive error was .002448,
about .245%. A common positive gain
cancels exactly without additive errors.
The rule still needs three calibrated
taps, a spatial separation and timing.

The [spacing controls](controls.csv) test
the small-h approximation. Keep the
same bar centers and times throughout.

| Spacing | Threshold | Correct while coupled | Correct after release |
| ---: | ---: | ---: | ---: |
| .125 | .0041875 | 1440 | 720 |
| .375 | .0376875 | 1440 | 720 |
| .625 | .1046875 | 1440 | 720 |
| .375 | .067 | 920 | 694 |
| .625 | .067 | 1378 | 720 |

The first three rows adjust the
threshold in proportion to h². Using
the original threshold on a bar built
to a different spacing caused errors.

## Did the record vanish?

The [measurements](tests.csv) already
suggest another explanation for the
failed readout. For b=1/24, a shift
of −.75 and both pulse amplitudes .67,
look at time 20 at x=−8.375.

| Protocol | Signs | Middle intensity / b² | C |
| --- | --- | ---: | ---: |
| Continued | Same | .5379231 | .0158500 |
| Continued | Opposite | .6059820 | .1051206 |
| Released | Same | .6209046 | .1232344 |
| Released | Opposite | .5959435 | .1239346 |

For that example the center intensity
still depends on the product. The
ordering has reversed. Curvature differs
very little, with both values above
the threshold. The same fixed decoder
can therefore miss a surviving record.

In all runs at least 95.3% of the
detector squared norm was on x≤−2 when
we switched, and over 98% at readout.
The u field includes a pulse traveling
left as well. These numbers do not
imply that v is spatially isolated from
all of u. At g=0 the equations guarantee
their subsequent independence, even
if the fields overlap.

## Checks

The [driver](curvature.py) uses 551's
Fourier evolution. Removing g=2 at time
16 changes the energy by the integral
of (1−|u|²)|v|². Positions and velocities
stay continuous. The work ranged from
−.00027922 to .00071697 within rounding.
The [checker](check.py) evolves v/b
by finite differences as in 556.

All decisions agreed. The closest C(.5)
to .067 differed by more than .00948.
The largest refinement change was below
1.36·10⁻⁷ and the discrepancy against
saved values below 5.43·10⁻⁸. At the
finer resolutions the largest relative
energy drift was below 7.59·10⁻¹⁰.
Edge and conjugation errors stayed
below 2·10⁻¹² on those grids.

    python run.py 564
    python -B experiments/564-curvature/check.py --details
