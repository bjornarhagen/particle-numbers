# 105 · Which wave counts inherit Riemann's zeros?

**The square and one rectangle inherit every nontrivial zero of Riemann's zeta function.** This follows from how many signed wave directions fit each squared wavenumber. The calculation uses a particular transform of the complete linear spectrum. The zeros do not identify frequencies at which a wave stops moving.

The distinction matters. With the first 160 shell labels of [84](../84-shells/) we saw **none** of the expected cancellations in ordinary finite sums. A small change of shape spoiled all ten tested matches in the continued transform. On the unchanged square a detector that puts extra weight on some modes can even create zeros away from the critical line.

## Where the connection comes from

A periodic box admits integer wave counts a,b along its two sides. Take sides 2π√D and 2π√(D/c) and keep D fixed as the wave counts vary. Removing the mass term from the linearized squared frequency and normalizing the area gives

    Q = D(ω²−2)/√c = (a²+c b²)/√c.

The box in the main launch comparison of 84 changed size with each shell, making every launch frequency √3. Here we use the **direction counts** from that study. For each fixed box count all modes, including both signs and excluding the spatial constant. We do not use amplitudes, nonlinear trajectories or winding.

At a complex argument s = σ+it, sum Q^(−s) over these modes to obtain Z_c(s), initially for σ > 1. Each contribution has phase −t log Q. Varying t scans patterns in the logarithm of the squared wavenumber. To evaluate the result at σ=1/2 we use analytic continuation via a Gaussian sum over the same modes.

There is a second way to do this calculation. The [plan](PLAN.md) explains why counting directions on the square and on the c=2 rectangle amounts to summing periodic signs over divisors. The resulting identities are

    Z₁ = 4 ζ L₋₄
    Z₂ = 2 · 2^(s/2) ζ L₋₈.

Here ζ is Riemann's function and L₋₄ and L₋₈ are distinct Dirichlet L-functions. Their periodic signs differ between the two geometries. The shared factor ζ accounts for the shared zeros. Conversely, even a genuine zero of one of these transforms might come from its other factor. A claim about **all** the zeros of an L-function goes beyond [the Riemann hypothesis](https://dlmf.nist.gov/25.10), which concerns ζ.

For c=5 the formula instead contains a **sum** of products, 5^(s/2)(ζ L₋₂₀ + L₋₄ L₅). See [Zucker and McPhedran, equation 2.10](https://arxiv.org/pdf/0708.1224#page=5). The second term can survive when ζ vanishes. All 480 direction counts through shell label 160 agreed exactly with the corresponding formulas for c=1, 2 and 5.

## What changed when we stretched the box

We used the first ten positive ordinates in [Odlyzko's table](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1) and refined those positions using the one-dimensional theta sum for ζ. The table reports the magnitude of the continued two-dimensional sum at σ=1/2. Smaller means closer to cancellation.

| Shape parameter c | At the first zero | Range across all ten |
|---|---:|---:|
| 1 | 2.52 × 10⁻²⁶ | 1.54 × 10⁻²⁷ to 1.21 × 10⁻²⁵ |
| 2 | 5.84 × 10⁻²⁷ | 2.02 × 10⁻²⁷ to 4.48 × 10⁻²⁶ |
| 1.01 | 0.01855 | 0.00561 to 0.27210 |
| 5 | 14.06731 | 0.33806 to 14.06731 |

All 20 inherited zeros passed the planned 10⁻¹⁸ threshold. The residuals reflect finite precision and the rounding of the known ordinates. At every height we also moved horizontally to σ=0.3 and 0.7 and vertically by ±1/8. Those 160 checks and the 20 changed-shape checks all exceeded 0.0056 in the rescaled units defined below. This tests the specified locations only. Zeros on other rectangles can move. See [Bétermin, Šamaj and Travěnec](https://arxiv.org/abs/2110.09368) for related analysis.

## What a finite spectrum gives

Stop at shell label N = a²+c b² ≤ 20, 80 or 160. At the first ζ zero on the square the magnitudes of the three ordinary partial sums were **3.20, 1.93 and 2.92**. The last increase illustrates why simply adding more shells is a poor test here.

Over all ten locations the smallest finite magnitude was 0.3575 for Q and 1.0991 for the original squared frequencies 2+N/65. Among 40 sequences of three cutoffs, just one decreased at both increases in cutoff. None of the 120 finite sums was close to the planned 10⁻⁸ threshold. The test of unsubtracted frequencies concerns finite measurements only.

## How an observer can supply the answer

* **Remove a match.** Discard the four square modes with Q=1. This subtracts 4 at every s. At each nontrivial ζ zero the new value is exactly −4.
* **Create a match.** Add positive weight g to all square modes with both indices even. Halving both indices gives the entire original lattice at a quarter of the squared wavenumber. The new transform is (1+g·4^(−s))Z₁(s).

At t = π/log 4 ≈ 2.26618 the new factor vanishes when σ = log g/log 4. The unweighted spectrum had magnitude above 2.63 in rescaled units at all three test points.

| Extra weight g | Zero placed at σ | Measured residual |
|---|---:|---:|
| √2 | 1/4 | 5.58 × 10⁻⁷⁶ |
| 2 | 1/2 | 2.90 × 10⁻⁷⁷ |
| 2√2 | 3/4 | 6.28 × 10⁻⁷⁶ |

The 21 mismatched, zero-gain and shifted checks all exceeded 0.47. The [plan](PLAN.md) also gives a construction using two positive gains to place a zero at any one prescribed nonreal point. The extra zeros belong to the detector's weighting. They have no bearing on the truth of the Riemann hypothesis.

## Reproduce

From the repository root run

```sh
python run.py 105
python -B experiments/105-spectral/check.py --details
```

The driver uses a Gaussian sum, the dual lattice and a logarithmic trapezoidal grid with 80-digit arithmetic. The two grid choices differed by at most 2.65 × 10⁻³⁴ in the recorded units. The checker uses an independent midpoint grid, direct counting, and Euler–Maclaurin evaluation of the analytic products for c=1, 2 and 5. Its reported residuals are recomputed from that midpoint grid and can differ in the final digits, especially close to arithmetic precision. The numerical comparisons are cross-checks. The exact zero statements follow from the identities.

* [counts.csv](counts.csv) contains direct and predicted signed direction counts.
* [zeros.csv](zeros.csv) contains all 200 location probes. It stores F = √cosh(πt) π^(−s) Γ(s) Z_c(s), including its real and imaginary parts. On σ=1/2 the [gamma identity](https://dlmf.nist.gov/5.4.E4) gives |F|=|Z_c|. Elsewhere F rescales the magnitude without moving zeros in the strip.
* [controls.csv](controls.csv) has 24 gain tests in F units, 120 ordinary partial sums in unscaled units and 10 exact lowest-shell deletions. The deletion rows are algebraic values at the indicated zeros. They do not evaluate at the rounded decimal heights.

## Public reproduction

The original protocol above used [Andrew Odlyzko’s starting values](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/).
This edition omits those inputs. It scans the completed one-dimensional
integral at quarter steps from 0 through 50 and bisects each sign change
110 times. The ten calculated heights round to the same 26 decimal places
as in the earlier calculation. The checker tests their order, range and
zeta residuals without consulting a table. This finite scan cannot establish
that a bracket contains only one zero or that none were missed.
