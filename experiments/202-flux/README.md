# 202 · One flux quantum changes the preferred winding, yet the wave keeps its turn count

**Sweep the flux from zero to one in the driven wave below, monotonically at any rate. A ring of length at least 25 that starts at field one and zero velocity cannot change winding.** The least-energy winding switches from 0 to 1 at half flux. The actual field stays in winding 0, even without damping.

This is an energy result. It also covers asymmetric perturbations of the initial velocity. At length 8π and initial kinetic energy up to .005 the same guarantee holds. The maximum speed of the sweep does not enter the proof. Reversing the sweep counts toward the total distance traveled by the control.

## A current with no change in winding

The imposed vector potential is A=2πΦ/L for flux Φ. Keep one gauge throughout the sweep. While the field is nonzero, the integer m counts full turns of phase around the ring. Subtracting the applied twist gives relative winding m−Φ. The model current is Im(conjugate(u)(∂ₓ−iA)u).

At Φ=1, a wave that kept m=0 has relative winding −1. If the flux stays fixed there, multiplying by exp(−2πix/L) gives a periodic solution of [170](../170-settle/) with winding −1. For positive damping, the current converges to the spatially uniform value −G(1−G²) where G=2π/L. At length 8π this gives **−15/64**. Convergence of the current in L² follows from convergence of the field in H¹. For smooth data the decaying and forced parts of 170 also give a bounded H² norm for this orbit. Interpolation then gives uniform convergence of the first derivative and thus of the current.

With damping removed, a quick linear ramp can instead leave the amplitude oscillating forever. The [scalar control](PLAN.md#what-the-winding-measures) is an exact solution in a potential well. Its winding stays fixed while its current oscillates.

## How the tests worked

Even the simpler [work estimate](PLAN.md#the-work-done-by-a-sweep) gives energy below .936121 for one monotone sweep from rest at length 25, and less on longer rings. A zero would require more than .939. Maximizing current at a given energy improves the estimate by accounting for the energy spent changing the field amplitude.

The table gives guaranteed total flux variation, rounded **down**. Both columns at zero energy apply to the launch from rest. The last column allows initial kinetic energy .005 with arbitrary smooth spatial profile.

| Length | Simple, from rest | Optimized, from rest | Optimized, perturbed |
| ---: | ---: | ---: | ---: |
| 25 | 1.00142 | 1.08408 | 1.00450 |
| 8π | 1.00427 | 1.08698 | 1.00720 |
| 216 | 3.10625 | 3.20318 | 2.96927 |

On the 8π ring the stronger test covers 0→1.04→1 from rest. It fails for 0→1.05→1. It also fails at initial energy .01 for a monotone unit sweep on that ring. These failures leave the actual winding open. All [forecast comparisons](controls.csv) passed.

## The sound-speed threshold is a different test

At fixed flux, write κ=G(m−Φ). On a uniform stationary twist, the current κ(1−κ²) has zero derivative where the undamped long-wave squared speed vanishes, at κ²=1/3. The first spatial harmonic on the finite ring begins to grow exponentially only above κ²=1/3+G²/6. On the 8π ring with m=0, the [mode comparisons](modes.csv) give

| Flux | Long-wave squared speed | Positive harmonic indices with exponential growth |
| ---: | --- | --- |
| 7/3 | Negative | None |
| 12/5 | Negative | 1 |

These are tests of the stationary branches at those fluxes. Even an unstable stationary branch remains an exact solution if given its exact initial state. A growing perturbation by itself does not establish a later change in winding.

## What this means for atoms

At zero drive and zero damping the equation shares the scaled order-parameter dynamics used by [Altman et al.](https://arxiv.org/pdf/cond-mat/0411047#page=2) near a lattice-boson transition. [Cominotti et al.](https://arxiv.org/pdf/1409.1835#page=2) describe the half-integer crossings in a different ring model. Our [time-dependent equation](PLAN.md#what-transfers-from-the-cold-atom-models) adds the uniform vector potential explicitly. A time-dependent change of phase alone would introduce extra terms.

A gas stirred by a localized obstacle, as in [Eckel et al.](https://arxiv.org/abs/1402.2958), has an additional spatial force. The [temperature dependence measured by Kumar et al.](https://arxiv.org/abs/1608.02894) and [thermal and quantum slips studied by Polkovnikov et al.](https://arxiv.org/abs/cond-mat/0412497) also lie outside this proof. The calculations predict no experimental lifetime.

Run `python run.py 202` and `python -B experiments/202-flux/check.py --details` from the project root. The [work table](work.csv) uses integer lower endpoints in units of 10⁻¹² for the simple one-quantum energy estimate and both variation bounds. Add one unit for the upper endpoint. The two implementations use separate root and arctangent bounds. They check the inequalities and branch formulas without simulating a sweep.
