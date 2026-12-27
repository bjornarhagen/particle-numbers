# 587 · How far does a record travel without switches?

Can one receiver drive another without
intervention between stages? Extend [570](../570-corridor/)
by two fresh receiver fields. Keep all
five waves and the same equations from
launch through the last observation.

## Static couplings

Let U_j=1−|j|² for j=u,C,D,E and
S=|v|². Use the free energy densities
of 570, with D,E of the same type as
C. Use the following interaction
potential on the periodic line [−96,96).

    V_link = −(g U_u S + h U_C S
                + r U_C U_D + s U_D U_E)/2

As in 570, each acceleration is the
Laplacian minus the gradient of the
potential in real components. The two
new reciprocal interactions are a
model extension. Use the bump f from
570 on four disjoint supports.

| Link | Coefficient | Support |
| --- | --- | --- |
| u,v | g=2f(x) | [−8,8] |
| v,C | h=2f(x+22) | [−30,−14] |
| C,D | r=k f(4(x+38)/3) | [−44,−32] |
| D,E | s=k f(4(x+52)/3) | [−58,−46] |

Use k=.75 unless noted. With disjoint
masks and k<1 the complete potential
is nonnegative. The carriers u,v use
570's initial data. Fix σ=+1. Prepare
C=D=E=1 at rest. No reset, change of
coupling, forcing or feedback after
launch. The masks can exchange
momentum with the fields.

## Launches and controls

Use n,a,signal,reference as in 570,
amplitudes in hundredths, b=1/n and
shift a/8. Take both ρ signs in
mode 0 at

    (20,0,66,71)   calibration
    (28,0,66,71)   lower carrier
    (20,3,71,66)   different launch.

At calibration also run

* Mode 1, g=0, both signs.
* Modes 2,3,4, one sign ρ=+1,
  h=0, r=0 or s=0 respectively.
* Mode 5, k=.5, both signs.

## Forecasts

1. The earliest possible responses
   anywhere in C,D,E are t=15,33,47.
   Their centers at −22,−38,−52 have
   bounds 23,39,53. These follow from
   speed one, the [1,17] launch of v,
   vacuum downstream and the allowed
   paths through the masks. Over 76
   units no signal from the initial
   data reaches the seam. Check both
   predictions on a 1/8 space and
   time mesh to 10⁻⁵ in the normalized
   deficits I_j=U_j/b².
2. Accumulate each I_j² over its own
   input mask support and time [0,76].
   Call this activity A_j. Use every
   sample in space with weight 1/8
   and Simpson integration at spacing
   1/8 in time. Define contrast J_j
   as the square root of the same
   integral for (I_j^+−I_j^−)². No
   sign inference drives the stages.
   Expect J_j>10⁻⁴ at each main stage.
   Predict J_E<J_C and a smaller J_E
   with k=.5. Report any gain. Expect
   the two n settings give similar
   normalized J_E within 25%.
3. For each stage calibrate on the
   two mode 0 base A_j readings.
   Choose the nearer reading with ties
   to +1. Freeze this rule and check
   the second and third launches and
   weaker coupling. Expect at least
   the n change retains the answers.
   Keep failures. The receiver uses
   neither the accumulator nor b. The
   final readout requires both.
4. Mode 1 should remove any dependence
   of C,D,E on ρ. In modes 2–4 predict
   vacuum beyond the missing link.
   Check to 10⁻⁵ in scaled deficits.

## Accounting

Use energy e including all links,
momentum density p=−Re Σ y_t* y_x
and total P. Check

    e_t = −p_x
    P′ = −∫ ∂_x^explicit V_link dx.

For the first use the weak form with
φ=f((x+38)/3). Integrate ∫φ′ p in
time and compare to the change in
∫φ e. For the second integrate the
four external forces in time. Use
Simpson at step 1/8, compare 1/4.
Report free energies, link energy,
momentum and impulse together. Require
relative total energy drift below
10⁻⁵ and both balance errors below
10⁻⁵ absolute at the recorded times.

## Tables and verification

Keys in ascending order

    mode den a signal reference rho

In tests.csv append t=0,20,36,48,60,76
and these columns for each time

    u v C D E links P impulse local flux

for the five free energies, interaction
energy, total momentum, integrated
external force, local window energy
and integrated weak flux. In controls.csv
use one row per launch, appending

    AC AD AE JC JD JE ansC ansD ansE
    early center blocked

for the activities, paired contrasts
(zero placeholder for unpaired runs),
answers (zero in modes 1–4), maximum
premature deficit anywhere and at
the centers and maximum beyond a
missing link in modes 2–4, else zero.
Round real observables to 10⁻¹⁰.
Use unrounded values for decisions.

Use NumPy and two resolutions each
of Fourier splitting and independent
scaled finite differences. Start with
8 and 16 cells per unit. Check numerical
differences below 10⁻⁵ times max(1,
absolute value), identical decisions
and edges at |x|≥94 below 10⁻⁷. Keep
any misses. These comparisons are
numerical, without continuum bounds.
