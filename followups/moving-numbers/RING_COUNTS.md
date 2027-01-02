# Count the positive readings directly

Experimental · [Short-track bounds](RING_SERIAL.md) · [Two lights](RING_UNIT.md) · [Verifier](ring_counts.py) · [Control](ring_count_check.py)

The [serial estimate](RING_SERIAL.md) at unit rates certified 62 copies of one unknown light on a 128-site track. **38 suffice with the same launch and observation.** The difference comes entirely from using binomial tails in the decision rule.

Place identical directed heavies on opposite sites. The single unknown light starts at one heavy. Check weight below four at T. Use independent launches. Let x bound the positive probability from above for I, y from below for A. Report A after at least j positives in m launches.

| Contact rate | T | x | y | m | j | I error at most | A error at most |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 256 | 0.00734 | 0.2081 | 38 | 3 | 0.276% | 0.840% |
| 4 | 256 | 0.00880 | 0.4370 | 13 | 2 | 0.567% | 0.634% |
| 16 | 128 | 0.000128 | 0.43894 | 8 | 1 | 0.103% | 0.982% |

The verifier rounds x up and y down. The largest two errors over the allowed intervals are the binomial upper tail at x and lower tail at y by monotonicity. The independent convolution checks that no smaller number of launches passes these rounded endpoint requirements with a deterministic count threshold. Actual probabilities may be more favorable. More detailed observations, randomized decisions, other launches and different clocks remain open.

The two-input check includes a separate aggregation window. Two unknown lights start together a quarter lap around a 4,096-site track. All rates are one. The [unit-rate proof](RING_UNIT.md) pays n/8 for reduction and allows 22n total elapsed time. Using x=0.054 and y=0.457 gives the earlier 22 copies with j=5. Comparing 22 and 38 without accounting for space and time would be misleading.
