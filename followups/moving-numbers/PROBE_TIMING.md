# Can a second look help without another specimen?

Experimental timing control · [Fresh comparisons](FRESH_SPLITS.md) · [Verifier](probe_timing.py) · [Control](forget_probe.py)

**One extra opportunity to read the weight improved all 82 covered raw comparisons and all 124 with balanced stock.** The extra sensor is assumed passive. The endpoint time and its distribution are exactly the same as before.

Start an independent probe with rate two alongside the existing independent rate-two stop. If the stop wins, keep only the stopped weight and mark the probe absent. If the probe wins, record the current ordinary weight, continue the same specimen and record the weight at the original stop. The probe fires in half the runs. Its actual time need never be recorded.

The first clock event has rate four. Each branch has probability one half. On the probe branch the remaining wait has rate two by memorylessness. The verifier propagates this joint law through every table event using rational arithmetic. Forgetting the probe returns the original stopped-weight law exactly. The control checks this and the two first-clock branches on 296 packets.

## Price on the same inputs

Keep the same alternatives and the [same sufficient 1% error bound](FRESH_SPLITS.md), allowing decisions on the observed pairs. A ratio above one means fewer initial particles suffice by this bound. Material per specimen and mean run duration are unchanged.

| Setup | Cases | Least ratio | Median ratio | Greatest ratio |
| --- | ---: | ---: | ---: | ---: |
| No extra particles, H≥2 | 82 | 1.079 | 1.262 | 1.641 |
| Add B+C | 124 | 1.079 | 1.371 | 1.781 |

The direction is expected. Grouping outcomes by their final weight can only increase affinity, by Cauchy–Schwarz inside each group. The calculation tests the magnitude and strictness. Both median ratios fall below the 1.5-fold increase in expected readings per trial. If readings themselves dominate cost, the conclusion can reverse.

These ratios concern a particular bound and a specific observation policy. They leave intact the negative result for a raw sample containing fewer than two heavy particles, where even the full trajectory cannot distinguish the alternative light splits.
