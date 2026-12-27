# 50 · Can a rotating field form a core that keeps a whole turn?

**We saw spatial turns in all 12 noisy starts on the main grid. None stayed in a concentrated core through the required interval.** A core prepared with one turn passed the same test from time 0 through 240, including a disturbance at 120.

Stand still and watch the direction of the field v rotate in time. Its signed charge Q measures this rotation, weighted by the field strength, and can vary continuously. Now freeze the field and walk around a closed path. The number of times its direction turns on that walk is the **spatial winding**. We supplied rotation in time and looked for winding that arose during the evolution.

## What we counted

We set [the decision rules](PLAN.md) before running the simulations. A turn had to register on three circles of radii 4, 5 and 6 around a grid face pierced by a possible vortex. To qualify as localized, it also had to pass the concentration test centered on that face. To persist, it had to connect to qualifying readings at every sample from time 100 through 240, including both sides of the disturbance.

| Starts | Runs | A turn at any sample | A localized turn at any sample | Concentration at the brightest eligible site at 240 | Persistent localized turn |
| --- | ---: | ---: | ---: | ---: | ---: |
| Noisy, main grid | 12 | 12 | 1 | 10 | 0 |
| Seed 1, finer grid and wider box | 6 | 6 | 0 | 6 | 0 |
| Seed 1, no disturbance at 120 | 3 | 3 | 0 | 3 | 0 |
| Seed 1, free wave | 3 | 0 | 0 | 0 | 0 |
| Flat, same taper | 1 | 0 | 0 | 1 | 0 |
| Prepared one-turn control | 1 | 1 | 1 | 1 | 1 |

Entries count runs. The brightest-site test can succeed far from a detected turn. Even the three free waves briefly passed that concentration test earlier. A single bright snapshot gives little evidence of lasting binding. The flat start concentrated without any three-circle turn, so the finite reservoir and its edges deserve attention.

## Two close calls

* **A short localized turn.** With seed 2 and negative shear, two faces at time 62 and one at 64 passed every spatial test. The final face could link to either earlier face. These were the only qualifying readings across all 25 initially unwound runs. They occurred well before the disturbance.
* **A longer sequence of turns.** With seed 1 and positive shear, dropping the concentration and 12-unit clearance requirements gave a chain from 40 through 106. The same span of 34 samples appeared on the finer grid and in the wider box. During that interval the highest ratio of core to shell power among eligible turn faces was 1.923 on the main grid, 1.918 on the finer grid and 1.921 in the wider box. The required ratio was 2. Even the relaxed chain ended before the disturbance.

These spans describe possible links between measurements. Several faces can sample a single strand. Links can also switch between nearby strands. We cannot infer the lifetime of an individual vortex from the longest chain. A moving or tilted structure can fail a probe, and a brief event can fall between samples.

## How we tested formation

We used the mixed rotating medium of [25](../25-speeds/) at w = 0.85 and coupling 4.5. A rectangular plateau with half-lengths 14, 10 and 12 tapers to vacuum over eight units on each side. We added smooth random variations in amplitude and phase, pairing each of four seeds with the three phase additions 0 and ±0.017xy. Within each seed the shear preserves total charge but changes energy and orbital angular momentum. The largest initial phase step between nonzero neighbors was below 0.77 radians. No start from this medium registered a turn on either set of probes.

We evolved both fields in a fixed cube with the absorbing layer of [15](../15-escape/). For the free control we kept the same starting v and evolved it as a free wave with u at vacuum. The positive control used a rotating profile with Q = 500 from [07](../07-binding/). Every two time units we sampled the fields. At 120 we applied the same uneven phase change to both time layers of v in the disturbed runs. This leaves the local charge unchanged and can change energy.

1. [Search for turns](detector.py) throughout the undamped interior with six units of clearance. Use the gradients of the two components of v to orient the circles. Require a single turn of the same sign on each circle at both 64 and 128 samples, phase steps below π/2 and minimum amplitude 0.10. Separately record smaller circles of radii 1.5 and 2.5 with minimum amplitude 0.08.
2. Test concentration where the full radius-12 neighborhood fits inside the undamped region. Inside radius 8 require charge at least 100, peak power |v|² at least 0.16 and mean power at least twice the mean in the shell from 8 to 12. Repeat around the brightest site with 12 units of clearance.
3. Orient each face normal to give positive winding. Link consecutive readings at most three units apart with normals within 60°. Keep the earliest reachable start for **every** face. Any missing sample breaks a chain.

The [checks](check.py) reconstruct the distributed launch charges, energies and orbital momenta, account for damping and the energy change at the disturbance, and test the chain search against synthetic examples. The absence of a persistent turn applies to these starts, probes and times. Only four random seeds were used, and only seed 1 was repeated on the changed grids.

## Reproduce

Run `python run.py 50` to regenerate [launches](starts.csv), [3,169 sampled states](history.csv) and [10,661 three-circle face readings](turns.csv). The [solver driver](formation.py) labels the extra sample immediately after the disturbance with `after = 1`. Blank concentration fields mean insufficient clearance. Run `python experiments/50-formation/check.py --details` to see both chain tests per launch. The `multiple` count flags faces with more than one possible predecessor anywhere in a run.
