# Read three identical lights on 32 sites

Experimental · [Motion and contact](RING_HEADINGS.md) · [Sign change](RING_SIGN_CHANGE.md) · [Verifier](ring_small_light.py) · [Control](ring_small_tails.py)

Take three copies of one unknown light. Launch them at **0, 4 and 16** with independent fair persistent directions. All hop rates are one. II keeps one input heading chosen fairly, AA produces the same I with a fresh fair heading. A scale sees three, then two, then one. Record only whether the weight is one at a chosen time.

| Time | Probability under III | Under AAA | Which input favors reaching one? |
| ---: | ---: | ---: | --- |
| 8 | 0.113574 | 0.099396 | I |
| 16 | 0.413618 | 0.420868 | A |
| 32 | 0.496772 | 0.543906 | A |

These values are rounded for instantaneous contact. With finite contact rate 10⁶ the correction to either exact probability is below 0.00031. The direction of the comparison is unchanged in every row. Eventually every trial ends at one. All three observations use precisely the same scale.

## A finite decision

Use the time-32 test in **2,600 independent launches**. Report A if at least 1,353 weigh one, I otherwise. For a finite contact rate of 10⁶ the chance of weight one is at most 0.4971 for I and at least 0.5435 for A. Exact binomial tails at those conservative endpoints bound the errors by 0.926% and 0.858% respectively. This consumes 7,800 copies of a single unknown light. The result is a sufficient count. It adds no heavy particle or shared direction. It does require the specified placement, calibrated time, memory law and fast contact.

## Verification

The [backward computation](RING_SIGN_CHANGE.md) calculates only the difference. Here a separate forward calculation propagates integer path counts for each of the eight labelled heading triples until first contact. It then propagates both remaining headings and the signed gap until the second. Each proposal after first contact has one idle choice and two moving choices. The conserved denominator at step k is 16·3ᵏ including the two heading choices at first reaction. Use the same Poisson enclosures for the observation time. The two computations agree within rounding bounds. The independent program checks the finite-rate allowance and both binomial tails without sampling.

To compare finite and instantaneous contact, insert a race at each encounter. A hop before reaction costs at most 3/K then 2/K. The probability either wait exceeds 50/K is at most 2 exp(−50). Otherwise the instantaneous path can be resumed unchanged after the pauses by memorylessness, with total delay at most 100/K. A difference at a fixed deadline then requires a proposal on the instantaneous path in the final 100/K interval, costing at most 300/K. Add these errors. This comparison uses only two reactions and the specified starting configuration.
