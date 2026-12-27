# 235 · When does the motion of a ripple count turns?

In a [sodium ring experiment](https://arxiv.org/pdf/1509.04759#page=4)
Kumar and colleagues measured flow from a precessing standing
sound wave. We ask whether this rate needs a weak sound wave,
what happens if its contrast reverses, and whether the clock
tests in [231](../231-kick/) and [234](../234-reference/) fit
the scale of that experiment.

This is a retrospective comparison. The reported numbers
were available before we designed the calculations. We have
no raw images or independent measurements. We will test a
model and its ability to distinguish integers under a stated
error rule.

## A translated density, even for strong interactions

In the units of [201](../201-movies/) take

    i u_τ = −u″ + U(τ,|u|²) u.

Assume smooth unique solutions over the interval used. U is
a real local interaction independent of angle. Start from a
uniform wave with m turns. At time zero imprint a known phase
f(θ) of period 2π, so the wave becomes exp(i m θ) F(θ) with
F=exp(i f). More generally the same translation applies to
any common envelope F prepared independently of m.

If v starts from F, then direct substitution gives

    u(θ,τ) = exp(i m θ − i m²τ) v(θ−2mτ,τ).

The spatial derivative cross term cancels the translation
derivative. The nonlinear term translates unchanged. With
I_q the coefficient of exp(i q θ) in the density and q>0,

    I_q(τ) = exp(−2i q m τ) A_q(τ),

where A_q comes from v. If F is even about zero, reflection
and uniqueness keep A_q real. A different known axis can be
used as origin. While A_q≠0 the orientation of this harmonic
is 2mτ modulo π/q. In physical time t this is the rate
mℏ/(M R²) for atomic mass M and ring radius R. We need no
smallness of U or f. We do need the symmetry. Tracking the
maximum of the entire density need not give this orientation
when multiple harmonics are present.

### Three controls

* **An asymmetric imprint.** At one chosen delay τ, replacing
  F by F(θ−2τ) gives the same full density for m as the
  original envelope for m+1. An unknown angular origin can
  imitate one turn. If instead we can prepare both F(θ) and
  F(−θ) on the same carrier m, multiply their q coefficients.
  This gives exp(−4i q m τ)|A_q|² for arbitrary F. A zero-flow
  calibration with the same F would give the directed factor
  exp(−2i q m τ) by division. Either procedure needs contrast.
* **An angular force.** Apply f=a cos θ with a≠0 and leave a
  potential b sin θ in addition to U. From [231](../231-kick/)
  the first density harmonic starts as

      I₁(τ) = a τ + i(−2ma + b/2) τ² + O(τ³).

  Indeed the initial current is m−a sin θ, K is its square
  and the force contributes 2(b sin θ)″ to acceleration.
  Thus b=4ma cancels the initial rotation even with m≠0.
* **No contrast.** In free evolution with f=a cos(qθ)
  all envelope frequencies are multiples jq. At τ=π/q²
  the free phases (−1)^(j²) translate the envelope by π/q.
  Its density is again uniform, irrespective of m. At a
  rational tick τ=π/P with nonzero contrast the orientation
  alone determines m modulo P/gcd(2q,P). The directed
  factor determines it modulo P/gcd(q,P). These follow by
  testing when the respective phase repeats.

## Compare with reported scales

The [experiment](https://arxiv.org/pdf/1509.04759#page=6)
used a 2 ms perturbing potential. This need not produce a
common instantaneous phase imprint in all moving frames.
The density was integrated radially and normalized against
an unperturbed profile. The [reported frequency and decay
time](https://arxiv.org/pdf/1509.04759#page=7) at zero flow
are 79.3(3) Hz and 25.6(1) ms. The
[Fig. 4 caption](https://arxiv.org/pdf/1509.04759#page=8)
lists the currents in panel order as −1,0,+1. The prose
reverses them, also in the [journal article](https://doi.org/10.1088/1367-2630/18/2/025001).
We will avoid assigning either sign to a measured panel.
Green lines indicate predictions. At
[35.1 ms](https://arxiv.org/pdf/1509.04759#page=9) the paper
reports a three-peak histogram for 614 preparations in total.
It gives no numerical fit centers in the text.

Use their predicted unit rate ω=1.25(7) degrees/ms in the
inner ring. Treat [1.18,1.32] as **a scenario interval**.
Reported uncertainties are not deterministic bounds. In
particular a separation in our model gives no classification
probability for their experiment.

For possible integers −M,…,M and a list of times t, compare
the recorded axes (period D=180°/q) or the directed factors
(D=360°/q). Allow one constant unknown ω within that interval
for each candidate explanation, with the same ω at all times
in that explanation. Assume nonzero contrast at each time.
For a pair m>n the possible differences d=mω−nω′ fill the
interval between the smallest and largest corner values.
Define the minimum separation

    G = min over pairs and allowed d of max over times t
        of distance(t d, D times the integers).

Errors of magnitude strictly less than G/2 in every angle
guarantee at most one candidate if G>0. At equality a midpoint
on each shortest arc gives common data. This addresses the
chosen angular readout only. With two times the objective
is piecewise linear. Test the interval ends, all bends at
t d a multiple of D/2 and all crossings where (t₁±t₂)d is
a multiple of D. An independent calculation will minimize
the maximum of two absolute affine functions over all pairs
of relevant multiples of D.

For spatial scales the public calculation uses an illustrative sodium
mass of 3.818 × 10⁻²⁶ kg. This replaces the earlier [isotope mass](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii&ele=Na)
and [unit conversion](https://physics.nist.gov/cgi-bin/cuu/Value?u).
The SI definition gives
[h](https://www.bipm.org/en/measurement-units/si-defining-constants)=6.62607015×10⁻³⁴ J s.
Compute the radius implied by ω, with the latter converted
to radians per second, via R²=ℏ/(mass ω). The reported
31 μm belongs to the outer ring. The imposed potential had
about 6 μm full width at 1/e² for the point spread function
and projected mirror pitch about .5 μm. These are **projection**
scales. We have no equivalent readout resolution here.

## Tests fixed before scoring

Use `sound.py` and `check.py` independently. Retain misses.

1. In `controls.csv` compute G exactly in degrees for M=1,2,3,4,9,10,
   q=1,2, both periods and times {17}, {35.1}, {17,35.1}
   in ms. The earlier time comes from the approximate peak
   list in the text. For q=1 axes at 35.1 alone predict G>40°
   for M=1 and G=0 for M=2. At the central rate ±2 are just
   4.5° apart modulo 180°. With both times expect G>30° at
   M=2, G positive but below 5° at M=4 and G=0 by M=10 due
   to overlap between rates for 9 and 10 turns. For q=2
   axes expect ambiguity even for M=1 at 35.1 alone.
   Check the directed q=2 result equals the q=1 axis result.
2. Also test the tick periods for P=2,…,20, q=1,…,4 by
   direct residue enumeration. Check the free contrast zero
   over a complete parity period. Test translation and
   reflection of free mode products for
   F=3+i z+z⁻² with z=exp(iθ), m=−3,…,3, each occupied pair,
   at P=7,8. Test the angular force formula for a=1,−2,
   m=−3,…,3, b=0,4ma and local coupling g=0,100 in U=gI.
   Compare exact first and second time derivatives obtained
   from the imprinted Hamiltonian with the current formula.
3. In `scales.csv` use ω=1.18,1.25,1.32 degrees/ms and
   compute the rotation after 35.1 ms, the inferred radius,
   the free delays for P=8,16 in 231 and P=9 for 234's A.
   Use the decay envelope exp(−t/25.6) at those delays in ms
   as a scale comparison only. Predict a radius between 10
   and 12 μm, a nominal P=8 delay within 1 ms of 35.1 and
   a remaining envelope fraction below .30 for that delay
   throughout. Compute the nominal rotation angle during
   the reported 2 ms application at m=1. Compare the imprint
   widths for A with 5,544 bins in 234 and the five-image
   extension. Predict the first transition is narrower than
   the projected mirror pitch by over a factor 1,000. The
   second should be broader than a pixel but narrower than
   the reported 6 μm optical width. Include the center spacing
   at 693 points. These comparisons concern length scales.
   No free release, ideal imprint or given detector accuracy
   can be inferred for this experiment.
4. In the same file compare the approximate alternating
   peak times 5,10,17,24,29,35 ms with t₀+j(500/f) ms at
   f=79.0,79.3,79.6 Hz. Choose t₀ minimizing the largest
   absolute residual, the midpoint of the largest and
   smallest implied offsets. Predict a worst error between
   .25 and 1.5 ms at each frequency. Test doubling the
   interval between alternating peaks, predicting an error
   over 10 ms. These times come from the same paper as the
   frequency estimate. This tests a reading of the period.

Use exact rationals for timing and phase comparisons. For
radius, lengths and decay scales compare to six decimal
places in μm, ms or unit fractions. A failed comparison
withdraws the numerical prediction. Failure of translation
or reflection would withdraw the dependent rate result. A
signed fit to individual panels or validation of this model
for a real trap is outside this study.
