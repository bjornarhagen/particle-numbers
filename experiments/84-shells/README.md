# 84 · One square can replay two primes

On the **same periodic square**, we made the wave labeled 65 behave like the wave at 5 or the wave at 13. We changed only which eight of its sixteen directions we excited. The amount of long-wavelength motion differed sharply. Each choice reproduced its corresponding smaller wave even when the motion became too strong for our simple prediction.

The table shows the percentage of generated squared field amplitude in wavelengths at least twice as long as the launch wavelength. The denominator excludes the launched modes and the spatial mean. It sums over space and all 97 snapshots through time 24. We call this fraction B. It measures the distribution of displacement. Energy also depends on speeds and gradients.

| Shell and launch | Directions | Weak B | Strong B |
| --- | ---: | ---: | ---: |
| 5, 45 or 65 copying 5 | 8 | 0.0030% | 10.8003% |
| 13, 117 or 65 copying 13 | 8 | 34.7081% | 27.3893% |
| 17 or 153 | 8 | 32.5634% | 27.3819% |
| 65, all directions | 16 | 22.3885% | 17.8488% |
| 137, all directions | 8 | 0.00145% | 5.8159% |

## How an integer becomes a family of waves

Take a square whose opposite edges join. A plane wave must fit a whole number of cycles along each edge. Write these counts as (a,b). For sides 2π√D, its squared physical wavenumber is (a²+b²)/D. All the integer points on the circle a²+b²=N have the same linear frequency. This set is the shell labeled N. A real wave uses conjugate coefficients at opposite points. We count both points.

At 137, (4,11) and its sign changes and axis swaps give eight directions. This is a real arithmetic pattern. We counted every signed direction directly for 1 through 160 in [lattice.csv](lattice.csv). Changing the dimension or stretching one axis changes which labels appear. The rectangle has sides 2π√D and 2π√(D/2), giving a²+2b²=N. The cube adds a third squared integer.

| Labels | Number tested | Present on square | Exactly eight on square | Present on rectangle | Present in cube |
| --- | ---: | ---: | ---: | ---: | ---: |
| Primes 4j+1 | 17 | 17 | 17 | 7 | 17 |
| Composites 4j+1 | 22 | 12 | 3 | 9 | 22 |
| Primes 4j+3 | 19 | 0 | 0 | 10 | 10 |
| Composites 4j+3 | 21 | 0 | 0 | 6 | 10 |

For example, 137 has 4 directions on the rectangle and 96 in the cube. On a one-dimensional ring it has none. No sum of two squares can give a remainder of 3 on division by 4 because each square gives 0 or 1. That exclusion applies equally to primes and composites. For related work on how lattice directions affect **random** waves on a torus, see [Krishnapur, Kurlberg and Wigman](https://arxiv.org/abs/1111.2800). We used prescribed waves and nonlinear dynamics.

## How to make the copies

For the first table we set D=N. That gives the same physical wavenumber 1 and frequency √3 everywhere. The mean energy per unit area is fixed at each launch strength. Larger squares therefore hold more total energy.

* Multiplying both coordinates by 3 and tripling the side repeats the same wave nine times. This takes 5 to 45, 13 to 117 and 17 to 153.
* Take all eight directions of 5 to (2a−3b,3a+2b). Squared length multiplies by 13. Take the eight directions of 13 to (a−2b,2a+b). Squared length multiplies by 5. Both sets land at 65. The two sets share four directions. Dividing by √65 converts each map into a rotation of the original physical waves.

Each rotated pattern fits the larger square. Its local dynamics must agree because the Laplacian is rotation invariant and the nonlinear force depends only on the field at that point. This argument applies at any strength for the exact prepared waves. We checked it by evolving the full larger squares. Across all five copies, the differences in the spatial mean, origin value and norm outside the launch and mean were below 4 × 10⁻¹³ after dividing the field by the squared launch strength. Exact copying leaves open what would happen if we slightly disturbed the pattern.

**Keeping the side fixed** restores frequency differences. We repeated the three simple comparisons in squares with D=65. Even at weak strength the root mean square of the generated field, excluding the mean and launch and divided by A², differed by factors of 1.86, 2.99 and 3.66 for 5 versus 45, 13 versus 117 and 17 versus 153. This time, changing the integer also changed the physical wavelength.

## Predicting what the motion generates

Set the second field and damping of [04](../04-core/) to zero. Keep the first field real and write it as 1+h. The evolution and initial data are

```
h_tt = Δh − 2h − 3h² − h³
h(0) = 0,   h_t(0) = A f
f = Σ c_k exp(i k·x/√D),   |c_k| = 1/√r
```

Here r is the number of excited directions. The main runs use equal phases. At weak amplitude the first term is h≈A f sin(ωt)/ω with ω²=2+N/D. Squaring it in the nonlinear force creates waves at q=j+k. Let F_q be the sum of c_j c_k over ordered pairs giving q. At second order the field divided by A² in each new mode is

```
ν² = 2 + |q|²/D
H_q = −3 F_q / (2ω²) × [(1−cos(νt))/ν² − (cos(2ωt)−cos(νt))/(ν²−4ω²)].
```

For nonzero q, the two endpoints must lie on a circle and its translate. They form at most one unordered pair. The magnitude of F_q is therefore independent of the launch phases. The mean F_0=1. There are r equal-index sums with magnitude 1/r and r(r−2)/2 other nonzero sums with magnitude 2/r. Thus the total squared source is 3−3/r. Equal counts give equal total source strength. The angles decide **where it goes**.

Take two close directions and subtract them by using the opposite of one. Both 5 and 13 give the difference (1,−1). Its squared physical length is 2/5 or 2/13 respectively. Only 2/13 falls below our long-wave cutoff of 1/4. At 137 the nearest directions are farther apart than this cutoff permits. The tiny weak result there resembles those at 29, 53, 73 and 97.

## Where the prediction breaks

We compared the signed Fourier coefficients of h/A² with H over space and time. We divided the norm of the difference by the norm of H. We excluded the spatial mean and launch, and charged the prediction for every measured mode it missed.

* At A=0.003 all 59 relative errors stayed below 3.05%. At D=N all stayed below 1.26%.
* At A=0.20 all 39 main runs exceeded 16.5% error. For 65 with all directions, 39.49% of the observed squared amplitude outside the launch and mean appeared in modes missing entirely from the second-order prediction.
* Scrambling the phases at 5, 13, 65 and 137 changed weak B by at most 0.00141 percentage points. At strong amplitude the changes ranged from below 10⁻¹² percentage points for 137 to 4.45 points for 5. This was one fixed phase draw per shell.

The nonlinear waves add measurable structure beyond the initial direction count. These comparisons provide no need for a separate prime-dependent force. We supplied the square, the launches and the labels.

## Checks and files

The [plan](PLAN.md) fixes the cases and thresholds. The solver uses a circular Fourier cutoff, exact linear propagation and local force kicks. It composes three symmetric steps with relative sizes w, 1−2w, w where w=1/(2−2^(1/3)). The transform side exceeds four times the retained radius, so aliased cubic products lie outside the retained disk. We measured the mean of (h_t²+|∇h|²)/2 + (2h+h²)²/4. The largest relative energy drift at the saved times was 3.56 × 10⁻⁶ or less. On the refinement subset, halving the step changed B by at most 4.20 × 10⁻⁶ and increasing the spectral radius by half changed B by at most 3.13 × 10⁻⁸. The largest change in relative prediction error was below 1.4 × 10⁻⁵.

Run `python run.py 84` from the project root. [trials.csv](trials.csv) gives all 118 setups and results. [traces.csv](traces.csv) gives measurements every 0.25 in model time, including the scaled origin and mean, squared norms and energy density. [channels.csv](channels.csv) gives each predicted direction, its complex source, time sums of observed and error squares and measured complex coefficients at times 1, 8 and 24. [check.py](check.py) independently constructs real cosine launches, computes their squared spectra and integrates the forced response by quadrature.
