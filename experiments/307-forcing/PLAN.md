# 307 · Can the nonlinear wave itself reveal primes?

Return to the damped wave of [156](../156-persist/). Use x
modulo 8π, θ=x/4, and fixed smooth complex functions F,G,H of
two angles of period 2π. The hidden positive integer n enters as
the number of repeats in a fast angle ψ=nθ. Launch

    u_tt + u_t/2 = u_xx + (1−|u|²)u,
    u(0,x) = F(θ,ψ),     u_t(0,x) = G(θ,ψ)+n H(θ,ψ).

Use a subscript 0 for the mean over ψ. Require H₀=0 at every θ.
This allows a velocity growing like n while keeping its spatial
integral bounded. The general profile need not wind n times.
Our two test launches do.

**Prediction.** On any fixed finite time interval the field
equals two rapidly traveling profiles plus a slower wave
independent of n, with uniform error O(1/n). The cubic term
can change this slower wave by an amount that persists as
n grows. With the measurement model of [305](../305-movies/)
the resulting movie still cannot decide primality at any
uniform confidence above 1/2. Here we observe field values
and allow interference and intensity. Derivatives are a
different resource.

## Separate the two directions

Put α=1/4, M=(∂_t+α)²−∂_x² and
D(z)=(1+α²−|z|²)z, so Mu=D(u). Choose the periodic function
P with P_ψ=4H and P₀=0. Set

    A± = (F−F₀ ± P)/2,      θ±=(x±t)/4,
    V(t,x,a,b)=exp(−αt)[A+(θ+,a)+A−(θ−,b)],
    Zₙ(t,x)=V(t,x,nθ+,nθ−).

Then MZₙ=0. Define a slow field U by

    MU = mean_{a,b} D(U+V),     U(0)=F₀,   U_t(0)=G₀,

averaging the fast angles **independently** and uniformly over
their circles. The mean of V vanishes. The correction to D(U)
is

    −2U mean |V|² − conj(U) mean V² − mean (|V|² V).

It is at most linear in U with bounded smooth coefficients.
Both equations have smooth solutions through any finite time.
For each original launch use the damped energy argument of
[138](../138-refine/). For U add ∫|U|²/2 to that energy.
Its derivative is bounded above by a constant times one plus
the augmented energy by the linear growth just noted. Thus
Gronwall bounds the energy, the one-dimensional embedding bounds
the field and the differentiated equations propagate smoothness
on each fixed interval.

### Why the slower wave sees both fast angles

Put W=u−U−Zₙ. Initially W=0 and

    W_t = G−G₀−P_θ/4+α(F−F₀),

evaluated at (θ,nθ). This is a fixed smooth function of two
angles of zero fast mean. Its integral on any bounded spatial
interval is O(1/n) uniformly in the endpoints. Take a periodic
primitive in the fast angle and use the chain rule. The endpoint
terms and integral of the slow derivative all carry a factor 1/n.

Use the d'Alembert formula for M. The initial velocity contributes
half its integral from x−t to x+t times exp(−αt). The source
is integrated on 0≤s≤t, |y−x|≤t−s, with weight exp(−α(t−s))/2.
Separate the source into D(u)−D(U+Zₙ) and

    D(U+Zₙ)−mean_{a,b} D(U+V).

For the second term use cone coordinates l=(y+s)/4,
r=(y−s)/4. The Jacobian for dy ds is eight. In the lifted
triangle, the fast arguments are now nl and nr. Split the
smooth integrand into its difference from the a average
and the difference of that average from the full average.
At fixed r the first part integrates to O(1/n) in l by
the same primitive argument, uniformly in r. The second
part integrates to O(1/n) in r at fixed l. The exponential
weight has bounded derivatives and the triangles stay of
bounded size through each fixed T. No spatial average at one
time would in general justify treating the two angles as
independent.

While |W|≤1 the remaining difference D(u)−D(U+Zₙ) is bounded
by C_T |W| since U and Zₙ are bounded. Thus the spatial
maximum of |W| at t is at most C_T/n plus a constant times
its time integral. Gronwall and continuity close the assumption
for sufficiently large n. This proves uniform O_T(1/n)
through T. It does not control spatial or time derivatives,
nor does it give a uniform estimate for unbounded T.

### What a camera can use

Allow the observations and histories of 305 on the field values,
with each chosen measurement supported in a bounded time window.
The window and gain may vary with the history. Use fixed smooth
profiles and continuous processing on closed bounded ranges.
For each fixed history, replacing u by U+Zₙ in products and
integrals against finite weights changes the result by a sequence
tending to zero. Smooth A± have absolutely summable fast Fourier
series, uniformly in their other angle, by integrating twice
by parts. Substitution therefore gives a fixed finite measure
on the circle with coefficients at n. Each harmonic gives
the phase n times a fixed angle, and products add these angles.
Integrate the resulting point weights over the observation
positions and times. Absolute summability bounds total variation.

The remainder tending to zero is handled by restoring finitely
many coefficients as in [305](../305-movies/PLAN.md). For
adaptive histories use the measurable kernels there. The
profile expansions converge absolutely on each bounded window
and their variation bounds and residual suprema are finite
per history. Include these bounds in the path cutoff in 305,
using a closed disk containing both the exact and approximating
integrals. Thus any uniformly reliable binary answer agrees
with a periodic one outside exceptions of zero density both
overall and among primes. This excludes primality. It does
not exclude parity or changing the preparation according to n.

## Two launches before scoring

For both take F=1/2+exp(iψ). At launch each fast lap circles
zero once. Translation symmetry permits solving a single
repeated cell, with spatial operator (n/4)² ∂²/∂ψ². Take

| Launch | G | H | Zₙ after removing exp(−t/4+iψ) | c |
| --- | --- | --- | --- | ---: |
| Standing | 0 | 0 | cos(nt/4) | 1 |
| Traveling | −exp(iψ)/4 | i exp(iψ)/4 | exp(int/4) | 2 |

The two fast-angle mean gives

    U″ + U′/2 = (1−U²−c exp(−t/2))U,   U(0)=1/2, U′(0)=0.

As a control omit the averaged force by setting c=0. Compare
both predictions with **the full nonlinear equation**. At
T=2π the predicted mean brightness is U(T)² plus exp(−π)
on the even standing inputs and all traveling inputs. On odd
standing inputs it is only U(T)². Use the threshold U(T)²
+ exp(−π)/2 for the corresponding launch to call even above
threshold. An exposure here must resolve the actual time.

At launch the angular current Im(conj(u)u_θ) at θ=0 is 3n/2.
With this additional derivative and exact gain the whole count
is recoverable by rounding after dividing by 3/2, given absolute
current error below 3/4. This breaks the limitation by changing
the sensor. The required current range grows with n. Energy
per unit length at launch, including the potential, is
(2n²+9)/64 standing and (4n²+11)/64 traveling. Neither is
uniformly bounded.

## Runtime, tests and rejection

Use n=15,16,31,32,63,64,127,128 on both launches. Include
odd composites as well as odd primes. Evolve through 2π, recording
π/2,π,2π. Use Python with NumPy. No previous data or numerical
pilot. The choices follow the formulas, with finite cutoffs below
as guesses. No fit to a simulated solution.

* In `forcing.py` use the Fourier grid on one fast cell at
  24 sites with 32n equal steps and 48 sites with 64n steps.
  Transform to y=exp(t/4)u. Alternate an exact linear wave
  evolution with velocity kicks from (17/16−exp(−t/2)|y|²)y.
  Use half kicks around a full drift, advancing the time in
  the drift. Compose three such steps with fractions a,1−2a,a
  where a=1/(2−2^(1/3)). Include all grid modes. Use classical
  fourth order Runge–Kutta for the slow prediction with 4096
  steps through 2π.
* In `check.py` use the original damped equation on 36 sites
  with spectral second derivatives in explicit fourth order
  Runge–Kutta and 128n equal steps. Independently integrate
  the slow field with the same time steps used for each wave.
  Both calculations evaluate the nonlinearity directly on
  the spatial grid. This gives 91,392 split steps in the
  driver and 121,856 wave steps in the checker. Replay all
  launches by default. No long-time extrapolation.
* In `waves.csv` save grid, launch, count, time in units of π,
  mean brightness, its prediction, and root mean square field
  errors against U+Zₙ and the c=0 alternative. Require the
  checker and each driver grid to agree within .0002 absolute
  on all four observables. Treat a numerical decision within
  .0002 of a threshold or a failed comparison as unresolved.
* In `controls.csv` use one row per launch and n with initial
  energy per length and current, maximum field error over the
  three samples on the fine grid, and final measured brightness
  minus the decision threshold. Check the launch readings against
  their formulas within 10⁻⁸. Predict that for n≥31 the field
  error stays below 4/n at all three samples and the averaged
  force beats c=0 at 2π. At those counts predict the correct
  parity sign for every standing launch with clearance above
  .005, and a positive result for every traveling launch with
  the same clearance. Retain smaller n as controls.

Keep every miss. The numerical checks compare finite grids
and two integrators. They give no rigorous error bar for the
continuum solution. The theorem gives a rate with a constant
depending on T and the profiles, without predicting a finite
cutoff at which 4/n must hold.
