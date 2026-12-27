# 200 · Keeping one square explains the missing partner guarantees

**At spacing 17 the earlier bound missed a reflected crossing by 35 sites. Keeping a positive term in the energy calculation gives two sites to spare.** This also explains the pairing at 15 and 16.

The positions were known from [184](../184-longer/) before this study. Here we ask whether the sign and location of one crossing force its partner without relying on a separate observation at the second cell. We reused the archived trajectories throughout.

## Why the estimate improves

The weighted energy of a field difference controls how much a distant change to the launch can affect one bond. The earlier argument in [123](../123-reach/) discarded a positive square from the sum of two successive energies. That square involves the same force difference X as the energy change. A large increase in the energy therefore also requires a large enough sum.

With step d=1/40 and coefficient b=133, the [new comparison](PLAN.md#keep-the-square) replaces the upper growth parameter d√b by d√[b/(1+d²b)]. This is already enough without the separate improvement from damping. The calculation uses the amplitude and cell bounds of the same runs as before.

## Which events now follow from reflection?

Here clearance is the available distance in sites minus the required distance. A nonnegative value proves that a reflected crossing with opposite sign occurs on the same tick. Entries are the worst clearance among the extra events at each spacing. All but the last column use the conservative initial factor one.

| Spacing | Prior | Tighter rounding | Keep square | Add damping | Also use pulse shape |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 13 | −216 | −214 | −186 | −185 | −173 |
| 14 | 8 | 10 | 35 | 37 | 48 |
| 15 | −2 | 0 | 28 | 30 | 42 |
| 16 | −8 | −6 | 25 | 27 | 39 |
| 17 | −35 | −33 | 2 | 4 | 16 |

At 17 the extra events are at relative bonds 1,051 and 1,125 on tick 1,985. Their reflection has 859 sites of clearance before subtracting the required 857. Even tighter rounding together with the actual pulse shape still misses by 22 sites without the square.

All 24 extra [event cells](events.csv) at spacings 14 through 17 passed the square test. The like-sign sector ++ is the key comparison. The alternating controls +− and −+ already have exact reflection in their reference rings. Each reflected target was also checked against the isolated group template so a baseline event could not masquerade as an extra partner. No extra events remained to test at 18.

At 13 all six extra events on tick 1,261 passed. Three cells on tick 1,593 failed every distance test. In sector ++ the loss at relative bond 962 has no partner. In sector −+ the same loss does have a gain at 702. This difference is why a failed clearance cannot by itself tell us whether the turn count will change.

## How far the estimate reaches

At tick 6,000 the required distance falls from 2,617 to 2,505 sites by keeping the square alone. The minimum integer spacing g satisfying 64g−448≥D therefore drops from 48 to 47. The saving of one slot refers to this spacing condition. The actual distance saving is 112 grid sites. With damping and pulse shape D falls to 2,487 and g to 46.

At tick 2,100 the corresponding distances are 944, 904 and 890. These [widths](widths.csv) still require suitable reference launches and amplitude bounds. They do not by themselves prove a rule for chains of arbitrary spacing.

Run `python run.py 200` and `python -B experiments/200-distance/check.py --details` from the root. The independent arithmetic checks cover 33 event cells and eight [growth estimates](rates.csv). They rely on the earlier trajectory and transfer certificates listed in the [plan](PLAN.md).
