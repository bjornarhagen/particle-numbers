# 26 · Does a prime number of turns protect a wave?

**A ring with 137 turns ended with one turn in either direction. A ring with 125 turns did the same.** The decisive choice was the number of ripples in the starting pattern. Adding a very weak third wave could even leave the 137-turn ring with zero turns.

We used the planar wave equation of [01](../01-ring/) on a closed ring. This time we supplied the starting turn count n. We added a weaker wave with n − m turns. The two waves reinforced and cancelled each other to different degrees around the ring, giving m ripples in brightness. We then let the whole field evolve.

| Starting turns n | Ripples near n/2 → final turns | Near n/3 → final turns | Near n/4 → final turns |
| ---: | ---: | ---: | ---: |
| 125 | 62 → +1 | 42 → −1 | 31 → +1 |
| 135 | 67 → +1 | 45 → 0 | 34 → −1 |
| 136 | 68 → 0 | 45 → +1 | 34 → 0 |
| 137 | 68 → +1 | 46 → −1 | 34 → +1 |
| 149 | 74 → +1 | 50 → −1 | 37 → +1 |

We chose the nearest whole number of ripples, rounding ties down. In one extra test with 137 turns we rounded 68.5 up to 69 instead. The remaining turn reversed direction.

Of the 31 starting counts from 120 to 150, ten kept a nonzero winding for **all three** ripple choices. Five were prime (127, 131, 137, 139, 149). Five were composite (121, 125, 133, 143, 145). In this range our choices test divisibility by 2, 3 and 4. They leave every count indivisible by both 2 and 3 with some winding. We found no special role for 137. It is an integer we supplied, with no physical identification with the inverse fine-structure constant.

## How a wave that was initially absent took over

Let θ run from 0 to 2π around the ring. A harmonic k has the form exp(ikθ), with k the signed spatial frequency in cycles per circuit. As in 01 we use a complex number u for each planar arrow. Set

```text
u(θ,0) = A [exp(inθ) + exp(i(n − m)θ)/2]
u_t(θ,0) = 0.75 i u(θ,0)
u_tt + u_t = u_ss + u − |u|²u        s = 24θ.
```

Each step of 2π/m around the ring multiplies u by the same phase exp(2πin/m). The equation preserves this symmetry. In particular, taking the product of two harmonics and the conjugate of a third in the cubic term produces frequency k₁ + k₂ − k₃. Starting from n and n − m, this gives only harmonics of the form n − jm for integer j. A uniform response is possible within this family only if m divides n.

Symmetry alone leaves many choices. The linearized equation at zero supplies a second test. The coefficient of harmonic k obeys

```text
a″ + a′ = [1 − (k/24)²] a.
```

Both launch harmonics oscillate and decay. A harmonic with |k| < 24 can grow exponentially. We chose the circumference and range of n so that, for each q = 2, 3, 4 and corresponding m, **exactly one** member of the family can grow. It is r = n − qm. For 137 and 46, for example, 137 − 3 × 46 gives −1. All 193 two-wave runs ended with this predicted winding at both late readings. In the linear control, the amplitude of r at time 5 stayed below 10⁻¹³. With the cubic interaction it exceeded 10⁻¹¹ in every one of these runs.

The early losses of winding occur as the field becomes very small. We cannot count individual phase slips from the saved snapshots. At times 60 and 75 the minimum amplitude exceeded 0.98 in all 229 runs, with phase differences below 0.02 radians between neighbors. We count turns by summing those differences, independently of identifying the largest Fourier component.

## Predicting how long the new harmonic takes to grow

The cubic interaction can create n − 2m immediately, from two copies of n − m and one conjugate of n. Its amplitude starts at order A³. Reaching n − 3m costs another two powers of A. More generally, at order A^(2j−1) the product contains j original waves and j − 1 conjugates. Its lowest possible frequency is n − jm. So the first possible contribution to r has power p = 2q − 1.

Doubling A should multiply the early response by roughly 8, 32 or 128. We measured factors of 7.92–7.93, 31.79–31.81 and 126.90–126.97 at time 5. If the resulting mode grows as exp(λt), halving A should delay its arrival at a fixed amplitude by p log(2)/λ. We used a threshold of 0.1, with A = 0.2 and 0.1. Across all 93 comparisons the delay agreed within 0.48%.

| n = 137 | Leading power | Predicted delay | Measured delay |
| ---: | ---: | ---: | ---: |
| m = 68 | 3 | 3.369 | 3.354 |
| m = 46 | 5 | 5.615 | 5.604 |
| m = 34 | 7 | 7.861 | 7.847 |

### Predicting an absolute time

The [solver](harmonics.py) also estimates the first crossing time from the equations. Keep the leading coefficients Uⱼ and Vⱼ of A^(2j−1) in the harmonics n − jm and n + (j − 1)m. Start with U₁ = 1/2, V₁ = 1 and zero for higher orders. Each coefficient follows its own linear equation, with a cubic source from previous orders. For Uⱼ sum `−U[a] conj(V[b]) U[c]` over positive integers a, b and c with a + b + c = j + 1. For Vⱼ exchange U and V. These are the combinations that reach the two extreme frequencies at that order.

We apply this smaller recurrence with the same spatial and time steps as the full field. It uses no measured crossing times. Its first crossing of A^(2q−1)|U_q| = 0.1 agreed with the two-wave runs within 0.026 time units. This approximation describes the initial growth, before the new mode saturates.

## How fragile is the symmetry?

We introduced two ways to break it, starting with A = 0.2. For the first we estimated how large a uniform addition would grow to 0.1 at the predicted crossing time of r. We used the linear response at k = 0, with the same initial rotation. This estimate gives a scale for competition between two modes. The actual outcome also depends on their subsequent interaction.

| n = 137 | Estimated uniform amplitude at launch | At 95% of estimate | At 105% |
| ---: | ---: | ---: | ---: |
| m = 68 | 2.01 × 10⁻⁴ | +1 | 0 |
| m = 46 | 1.20 × 10⁻⁷ | −1 | 0 |
| m = 34 | 1.09 × 10⁻¹⁰ | +1 | 0 |

For 125 and 149 the same relative choices also kept or erased the turn. These samples do not locate an exact transition. Adding a wave changes the initial energy and charge slightly. We apply the same rotation rate to the entire new field.

For the second test we added a third high harmonic 2(n − m) with amplitude 10⁻⁵ A, leaving the initial uniform component zero. Mixing two copies of n − m with the conjugate of the third wave now reaches zero frequency directly. This erased the winding for q = 4 in each comparison and left it intact for q = 2 and 3. The higher the power needed to generate the surviving wave, the easier it was to overwhelm here.

## Reproduction and limits

Run `python run.py 26` at the project root. The experiment uses NumPy and the full periodic field, with no frequency filter. We increased the damping from 0.1 in 01 to 1 and chose length 48π. We used N = 48m sites and spacing h = 48π/N. A shift by one ripple spans exactly 48 sites. For n = 137 and A = 0.2 we repeated the three main two-wave choices with one extra site, where that exact symmetry is unavailable. We also repeated them and their disturbances with 96m sites. All late turn counts agreed. Doubling the resolution changed the two-wave crossing times by less than 0.031 and the estimated competition scales by under 2%.

The spatial difference replaces (k/24)² by K² = [2 sin(πk/N)/h]². Set dt = 1/ceil(2/h) and use centered damping and a Taylor start. For the growing root z > 1 we use λ = log(z)/dt with (1 + dt/2)z + (1 − dt/2)/z = 2 + dt²(1 − K²). We interpolate log amplitude between time steps for the first crossings.

* [counts.csv](counts.csv) gives one row per launch. The labels `pair`, `low`, `high` and `third` denote the two-wave case, the two uniform additions and the extra high harmonic. `leading_time` and `balance` always describe the original pair. A blank `measured_time` means the harmonic r never reached 0.1 during the run. `first_mixing` measures the amplitude at n − 2m after one step. `linear_5` gives the amplitude at r with the cubic term removed through time 5.
* [spectra.csv](spectra.csv) gives seven snapshots per launch. Columns `h0` through `h4` give amplitudes at n through n − 4m. `off_max` is the largest amplitude outside that whole family n − jm, using signed frequencies on the sampled grid. Even a nominally symmetric launch has roundoff. In two-wave runs the largest such amplitude was below 0.000014. `charge` uses the adjacent-layer convention of [15](../15-escape/).

Run `python verify.py` to check the mode generation, timings, charge decay, grid comparisons and late winding counts. The period of the imposed ripples, the interaction and the chosen circumference all enter the result. These runs give no evidence that waves select prime numbers on their own.
