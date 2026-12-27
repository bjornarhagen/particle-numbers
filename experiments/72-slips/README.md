# 72 · A ring keeps a signed record

**A ring that started with zero turns could finish with three turns that it cannot unwind on a specified continuum restart.** It needed a single smooth velocity profile and no later input. The number of times the field dimmed was a poor guide to what it kept. None of the 24 main settings passed our [one-slip-per-dip test or regular-clock test](PLAN.md).

## Why three can mean seven

At damping γ = 0.16 and launch strength A = 4.8, the local amplitude dipped three times. We detected these dips from magnitude alone. A separate measurement tracked the phase around each space–time cell. On the h = 0.125 grid we found seven signed crossings.

| Local dip to recovery | Slips during the dip, with times rounded up to the end of each step | Winding after recovery |
| --- | --- | ---: |
| 2.20–3.05 | −1 and −1 at 2.45, +1 at 2.50 | −1 |
| 5.05–6.20 | −1 at 5.35, +1 at 5.60, −1 at 5.65 | −2 |
| 8.85–10.10 | −1 at 9.15 | −3 |

Each dip left one **net** negative turn in this run. Both of the first two contained extra crossings, so the stricter prediction failed. Each of the three detector thresholds gave three dips. The final −3 survived twice and half the grid spacing and halving the time step alone. Reversing the launch velocity or mirroring its spatial profile gave +3. A symmetric velocity profile with equal RMS also had three local dips. It produced nine crossings of each sign around the ring and finished at zero.

At the same damping and A = 7.2, five dips left just four negative turns. At γ = 0.08 and A = 4.8, six dips left five negative turns. In this latter case a positive slip occurred far away at x ≈ 136 at time 43.6, long after the last local dip. Even a good local record can miss a later change elsewhere.

## Every main launch

Both main grids agreed on every final winding. The table gives the number of primary local dips and the numbers of positive and negative slips on h = 0.125 using diagonal AC. W is the final winding. [Detailed checks](check.py) with `--details` show each grid, both triangulations, both alternative thresholds and all controls.

| A | γ=.08 dips | (+,−) | W | γ=.16 dips | (+,−) | W |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.6 | 0 | 0,0 | 0 | 0 | 0,0 | 0 |
| 1.2 | 0 | 0,0 | 0 | 0 | 0,0 | 0 |
| 1.8 | 1 | 0,1 | −1 | 1 | 0,1 | −1 |
| 2.4 | 2 | 0,2 | −2 | 2 | 0,1 | −1 |
| 3.0 | 4 | 0,3 | −3 | 2 | 0,2 | −2 |
| 3.6 | 4 | 1,5 | −4 | 2 | 0,2 | −2 |
| 4.2 | 5 | 1,6 | −5 | 3 | 3,6 | −3 |
| 4.8 | 6 | 3,8 | −5 | 3 | 2,5 | −3 |
| 5.4 | 6 | 4,8 | −4 | 3 | 3,6 | −3 |
| 6.0 | 7 | 6,11 | −5 | 4 | 3,7 | −4 |
| 7.2 | 10 | 10,14 | −4 | 5 | 3,7 | −4 |
| 8.4 | 10 | 12,17 | −5 | 5 | 3,8 | −5 |

The adjacent strengths 4.2, 4.8 and 5.4 at γ = 0.16 all gave three dips and W = −3. None gave just three slips. At γ = 0.08 and A = 2.4 we did see exactly one negative slip per dip, but only twice. We required at least three. Only A = 7.2 and 8.4 at γ = 0.08 gave enough dips for the clock test. The largest prediction errors on either grid exceeded 1.34 initial mean intervals, far above the 0.1 limit.

All six finer-grid and shorter-step checks reproduced the corresponding final winding. All six pairs of reversals flipped it. Every symmetric control gave zero. Launch direction and strength matter. The crude independent-point estimate of |W|, rounding A/(2πγ), was too large at **every** main setting. It ignores field gradients, changes of amplitude and cancellations. At weaker damping even the order of final magnitudes was nonmonotonic.

## What can last

All 78 trajectories retained constant winding from 120 through 640. The smallest chord magnitude anywhere during this period exceeded 0.931. The last recorded slip was by 51.175. Both triangulations agreed on signed changes, as required by their shared boundary. There were no unresolved patches at the planned cutoff. **Nine** runs gave different unsigned totals depending on the diagonal. This limits how literally one can count pairs during a collapse.

The [energy argument](PLAN.md#can-the-field-ever-erase-the-record) gives a stronger result under an explicit assumption. Use the last displacement and velocity as piecewise-linear initial data for a continuous, energy-dissipating solution of the same wave equation. A zero would cost at least 0.9291383 energy units. The estimate includes both directions around the ring and the possibility that the entire field stays small. Of 78 final fields, 46 were below this threshold by more than 10⁻⁶. Fourteen had zero winding, ten had magnitude one, ten had magnitude two and twelve had magnitude three. The example with three retained turns had energy 0.71180. With no future zero, the winding cannot change on that restart. For the 32 fields above the bound, future erasure is undecided.

This is a statement about restarting from the **computed** fields. It does not certify a continuum evolution all the way from the smooth launch or an arbitrary future finite-difference update. We found storage of a signed total and no evidence here of an indefinitely ticking clock or a robust one-for-one count of independent brightness events.

## Reproduce

Run `python run.py 72` at the project root with NumPy and a C++17 compiler. The [driver](slips.py) initializes the profile and the [solver](ring.cpp) evolves the field. The initial angular velocity integrates to zero. Its sharp spatial rise and broad return break reflection symmetry without imposing a turn count. Time and length are in simulation units.

* [trials.csv](trials.csv) reports the settings, energy, charge and late minima. The half-step energy plus damping work minus the discrete potential correction closed to within 1.2 × 10⁻¹⁰. Absolute adjacent-layer charge stayed below 1.1 × 10⁻¹¹.
* [history.csv](history.csv) records local site magnitude, global minimum chord magnitude and winding at every step through time 120, then every four time units. The late minima also include intermediate steps.
* [events.csv](events.csv) gives the corners of every detected or ambiguous patch. A and B are the previous and current left values. C and D are the current and previous right values. Signs come from the indicated triangle orders. Multiply the tick by the run's time step to obtain the upper endpoint of each crossing interval.
* [final.csv](final.csv) gives all components of displacement and centered velocity in spatial order. Run `python -B experiments/72-slips/check.py --details` to recompute the final winding, integrate the restart energy analytically, reconstruct the previous layer, and verify the sign totals and thresholds.
