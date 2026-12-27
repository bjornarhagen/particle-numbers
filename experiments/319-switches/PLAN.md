# 319 · Can we catch the predicted turns coming back?

[315](../315-tipping/) predicts a repeated loss and return
of all n turns before a wave finally keeps zero turns. The
proof gives no practical starting n. Here we look for the
effect in finite simulations, including cases where the
timing and direction forecasts might fail.

No wave simulation pilot. Only the [315 bounds](../315-tipping/bracket.csv)
and the earlier experiments with the two endpoint launches
informed the design. The counts follow from the predicted
width of about .0454 time units and the interval 2π/n
between widest and narrowest ripples.

## Prepare the launches

Use one repeated cell ψ=nx/4 modulo 2π. Put ω=n/4 and

    u_tt + u_t/2 = ω²u_ψψ + (1−|u|²)u,
    u(0) = 1/2 + exp(iψ),     u_t(0) = s(−1/4+iω)exp(iψ).

Take s₀ and R from the **midpoints** of the speed and
direction intervals of 315, including their rounding.
For a tuning k take s=√(s₀²+k/ω). Use these 20 launches.

* k=0 at 509,510,511,512, 1021,1022,1023,1024 and
  2039,2040,2047,2048. Each group begins with a prime.
  Nearby counts and counts a turn apart can catch alias
  or even/odd effects. The equation has no prime label.
* k=−1/4 and +1/4 at each of 509,1021,2039.
* s=0 and s=1 at 1024 as direction controls.

Use y₀ as a numerical estimate of y from 315. At c=1+s₀²
integrate its scalar equations for U,U′,A,B,Y,Y′ to time
20 by fourth order Runge–Kutta with steps 1/256. Put

    λ=(√17−1)/4,    μ=(√17+1)/4,    γ=√17/4,
    y₀=exp(−20λ)(Y′(20)+μY(20))/(λ+μ),
    L=y₀(kR+i),
    t₋=log(ωs₀/|L|)/γ,     t₊=log(ω/|L|)/γ.

The predicted final direction is L/|L| and the switching
window is [t₋,t₊]. Predict y₀>0. Using a finite time for
this coefficient and a rounded critical setting introduces
errors. The rounding error in s₀, when expressed in units of
k, is below 10⁻⁷ at these counts. No fit to the PDE results.

## Identify a switch

Integrate through 8π. Sample at integer j from 0 through
32n with ωt=jπ/16, or t=jπ/(4n). Let fₘ denote the discrete
Fourier coefficients in one cell. Using D=|f₀|+exp(−t/4),
record the normalized gap and omitted amplitude

    g=(|f₁|−|f₀|)/D,     b=Σ_{m≠0,1} |fₘ|/D.

Assign n turns for g>b+.001 and zero for g<−b−.001.
Otherwise leave the sample undecided. On the trigonometric
interpolant either strict decision is justified by deforming
to the dominant mode. The full ring has n copies. No phase
unwrapping between neighboring pixels is needed. A pair
of opposite decisions witnesses a zero between the samples
for any continuous interpolation between these curves.
Signs on both spatial grids test numerical stability.
This gives neither a certified error against the true
PDE nor a proof of how many zeros lie between samples.

For the 18 tuned launches skip undecided samples and save
the ordered pairs of indices on either side of each detected
change in `windows.csv`. Include t₋, t₊, n, k, number of
changes and number visible on just the aligned samples
j divisible by 16. Save the first zero-turn sample time
and the last n-turn sample time where available. These
are detected times and can miss earlier or later events.

In `extrema.csv` keep g,b and decision at every multiple
of eight in j with t₋−.12≤t≤t₊+.12. Here the leading
ripples alternate between their largest and smallest
amplitudes. The aligned samples alone include only the
largest. For a spatial control consider just 128 points
around the full ring at n=512,1024,2048. Every point
samples the same cell position, so the 128-point curve
is constant even at launch. Require this identity by
integer arithmetic and a full n-turn decision at launch
on the fine cell.

In `late.csv` use all 20 launches and times 4π,6π,8π.
Record the complex mean, its direction error in radians
relative to the predicted terminal direction, and the
root mean square of u minus its mean. For s=0 use right,
for s=1 left. These finite times do not measure a limit.

## Two numerical methods

Use NumPy with spatial Fourier derivatives and evaluate
the nonlinearity on each grid. Batch independent launches
in the common phase clock. Use 315's `bracket.csv` as
the only table input.

* In `switches.py` take 16 sites per repeated cell and
  64n steps to 8π. Use [307's](../307-forcing/PLAN.md#runtime-tests-and-rejection)
  exact wave drift with kicks and symmetric fourth order
  composition in the transformed field exp(t/4)u.
* In `check.py` independently integrate the original
  damped equation at 24 sites and 32n steps. Use a
  modified midpoint method with extrapolation. Over a
  step of size h, run m=2,4,6,8 substeps on y′=F(y).
  With H=h/m, start y₁=y₀+HF(y₀), continue by
  yⱼ₊₁=yⱼ₋₁+2HF(yⱼ) and return
  (yₘ+yₘ₋₁+HF(yₘ))/2. Interpolate the four returned
  values as a cubic in 1/m² to zero. This costs 24
  right hand side evaluations per full step when run
  separately. Check the coefficients by exact arithmetic.
  Independently evaluate the slow predictor with steps
  1/512 through 20.

For the linear test equation the extrapolated update has
polynomial P(z)=Σ_{i=0}^8 zⁱ/i! + z⁹/645120. This follows
by the stated recurrence. With q=x²,

    |P(ix)|²−1 = q⁵(−774144+71680q−1536q²+q⁴)/645120².

At the largest spatial mode of the free wave, |x|=12π/16
so q<6 and the polynomial in parentheses is negative.
This is a stability check on the free oscillations. It
does not establish accuracy for the forced wave. The
agreement tests below matter because even a small gain
or phase error can be amplified near the critical launch.

## Predictions and rejection

These are guesses about finite simulations. Test each
launch separately.

* All 18 tuned launches start at n and end at zero. Every
  sample before t₋−.12 gives n and every sample after
  t₊+.12 gives zero. Expect at least 3, 5 and 9 detected
  changes respectively in the three increasing count groups.
  The first detected zero count and the last detected n
  count are each within .045 of the corresponding t₋ and
  t₊. Sampling only the aligned ripples detects one change.
* At 8π every mean has modulus within .1 of one, the
  remaining root mean square ripple is below .005 and
  every direction is within .20 radians of its predicted
  limit. For tuned launches with n≥2039 predict direction
  error below .08 radians.
* Require t₋ and t₊ agreement within 10⁻⁵. Require both
  grids to agree on g,b at saved extrema and on late mean
  components and ripple sizes within .0005, and on late
  angles within .002 radians. Check all saved change
  witnesses and strict extrema decisions on the other grid
  with clearance above .0001 there. Also compare both
  change counts, early and late decisions outside the
  tested window and the times of the first and last
  detected changes independently using the same .001
  decision rule. Allow up to two sample steps disagreement
  on each detected time.

Retain all misses. A failed grid comparison leaves the
affected inference unresolved. So do conflicting threshold
decisions across grids. A lower count certified by common
witnesses can still be reported separately. An early or
late change is a test of the **finite** prediction. The
asymptotic statement in 315 has no claimed finite cutoff.
