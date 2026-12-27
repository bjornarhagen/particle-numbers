# 231 · Reveal a current with two opposite phase imprints

An ideal atomic wave with seven turns backward has uniform
density. So does one with eleven turns forward. On a free ring
both stay uniform forever. Give each wave a known ripple in
its phase, then repeat on a fresh copy with the ripple reversed.
**The difference in how the two densities begin to accelerate
reveals the original current.** For these examples the signals
are +112 cos θ and −176 cos θ.

This calculation uses the initial rate of change of a rate.
Taking pictures at fixed intervals poses a different problem.
On a free ring sampled every π/16, even arbitrarily many
phase patterns applied at those ticks can miss sixteen turns.

## Reading the current

Use a single smooth wave on a thin ring, with identical
preparations, mean density one and the time units of
[201](../201-movies/). Apply exp(i sin θ) on one preparation
and exp(−i sin θ) on another. Both add zero net turns.
Let I be the initial density and J the initial density times
the phase slope. Immediately after the imprint measure

* F, the average of the two time derivatives of density
* D, the second time derivative of the first density minus
  that of the second.

With primes for angular derivatives, the [equations](PLAN.md#two-opposite-imprints)
give F=−2J′ and D=16(J cos θ)″. An unknown common scalar
potential, even one depending on the local density, drops out
of the difference. The phase ripple makes a previously constant
part of the current visible as a cosine.

Integrating F gives the current up to its mean. To find that
mean, average −D cos θ/8 − F sin(2θ)/4 around the ring. For
a nonvanishing pure wave, the winding is the mean of J/I.

| Wave | Mean current | Winding |
| --- | ---: | ---: |
| Amplitudes 2,1 on modes −1,1 | −3/5 | −1 |
| Amplitudes 1,2 on modes −1,1 | +3/5 | +1 |
| [201's A](../201-movies/) | −11/5 | −3 |
| [201's B](../201-movies/) | +1 | +1 |
| [Complex example C](PLAN.md#tests-fixed-before-scoring) | −18/11 | −1 |

The first two waves have identical free density movies before
any imprint. The opposite imprints separate them. Rounding
the mean current would give the wrong integer for A and C.

### Three ways to misread the signal

* **Different forces.** Potentials +4 cos θ and −4 cos θ in
  the respective arms make a wave at rest look exactly like
  a free one-turn wave through second order in time.
* **Mixtures.** An equal incoherent mixture of modes ±1
  imitates a pure wave at rest through the same order in free
  evolution. The current describes an ensemble in this case.
* **Zeros.** The wave proportional to 1−exp(iθ) has mean
  current 1/2. Its phase is undefined at θ=0, so it has no
  winding around the whole ring.

## Exactly what a clock misses

Set the potential and interaction to zero. At a delay π/P
for an integer P≥2, take P exact density images on separate
preparations, with imprints exp(i l sin θ) for l=0,…,P−1.
Include the initial density. **These data determine winding
modulo P.** No choice of additional phase masks at these clock
ticks can distinguish every pair differing by P turns.

The [proof](PLAN.md#what-survives-at-one-finite-delay) groups
angles separated by one Pth of a lap. At this delay the free
wave mixes only P input values for each output angle. The
different imprints let us recover the phase differences of
neighboring inputs. Two waves give the same images exactly
when their ratio has modulus one and repeats every Pth of a lap.
Such a factor changes winding by a multiple of P. It passes
through each propagation step with just a half-turn translation
and commutes with every mask. This also covers masks chosen
from earlier identical readings.

| Test at the indicated delay | Largest difference without imprint | With the set of imprints |
| --- | ---: | ---: |
| A and B at π/8 | 0 | 3.495 |
| A and A with eight added turns at π/16 | 0 | 3.733 |
| A and A with sixteen added turns at π/16 | 0 | 0 |

These are maxima over the **sampled angles** in the
[clock tests](clocks.csv). We used [208's](../208-leak/)
extra factor with r=1/2. The zeros in the table hold at every
angle by the proofs. At π/7, π/8 and π/16 together even 112
added turns can stay hidden.

There is also no uniform positive tolerance with fixed finite
angular bins and unrestricted input frequencies. As r approaches
one the extra turns can be confined to ever smaller regions.
The [bin bound](PLAN.md#what-survives-at-one-finite-delay)
applies at any times under the **same** phase masks in both
comparisons. For a deterministic adaptive choice, common noisy
readings within tolerance can keep the choices identical.

[Kumar et al.](https://arxiv.org/abs/1509.04759) observed the
precession of sound waves to measure flow. [A fermionic ring
experiment](https://arxiv.org/abs/2204.06542) used phase
imprinting to create circulation and interferometry to read
it. The results above concern ideal equations and simulated
images. We have no observations of a gas here.

## Checks

[kick.py](kick.py) applies the imprinted Hamiltonian twice.
[check.py](check.py) uses pairs of modes and recovers current
from D alone. All [21 comparisons](response.csv) passed using
exact arithmetic, including the deliberate false signal.
The r and i suffixes mark real and imaginary Fourier parts.
The final columns are mean squared density accelerations.
Blank windings denote the node and the mixture.

For each of eight clocks we checked seven waves by discrete
Fourier propagation and an independent quadratic phase sum.
The product identity passed within 10⁻¹¹. At P=2 through 8,
elimination and polynomial interpolation both recovered the
scaled products within 10⁻⁶. We tested only forward propagation
at P=16. The ranks give the number of distinct imprint factors
at π/(2P) and at zero. At zero the chosen equations lost rank
on every clock. The raw columns use the unmodified image.

Run `python run.py 231` to regenerate and
`python -B experiments/231-kick/check.py --details` to verify.
