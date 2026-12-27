# 104 · Why the first seven slots matter

The first difference needs **three positions together**. They span six gaps on the 27-slot ring in [100](../100-obstructions/). Counting both ends gives seven slots. A memory that takes one new sample per step first has all seven at step seven. A rule that reads one more neighbor on each side per update gets there in **three updates**. Reaching all seven makes a distinction possible. Whether we see one depends on the measurement.

We tested the [plan](PLAN.md) on 37 pairs, 296 filters and 9,472 combinations of a pair and a local update rule. All exact predictions held. The proof in the plan applies to the two constructed families for arbitrarily large odd parameters. The separate reflection example is a finite check.

## What changes at seven

Mark the following positions on two rings, starting at zero.

    X = {0,1,6,10,12,19}
    Y = {0,6,7,12,16,25}

Read consecutive slots in increasing order, starting once at each of the 27 positions and wrapping around. Through length six, **every word occurs equally often** in the two rings. At length seven the only differences are

| One extra in X | One extra in Y |
|---|---|
| `1000101` | `0000000` |
| `1000000` | `0000101` |
| `0000100` | `1000001` |
| `0000001` | `1000100` |

Only offsets 0, 4 and 6 vary. Each word with an odd number of these three marks occurs once more in X. Each even one occurs once more in Y. Ignore **any** of the three positions in the measurement and the columns pair up exactly.

For any rule applied identically at each start, add its outputs on the left and subtract its outputs on the right. This gives the entire ring difference X minus Y. Mathematically this is a third mixed finite difference. Even an elaborate calculation can return zero. It suffices for its output on these eight words to be a sum of terms that each ignore at least one of the three switches.

For example, count the windows that have at least one, two or three of the three marks. The differences are +1, −2 and +1. These reach both limits for any increasing rule with outputs between 0 and 1. Testing odd parity gives +4, the largest possible difference with that output range. Of the 256 binary assignments to the eight words, 70 give a tie. This count treats all assignments equally. A particular update law can heavily favor some assignments over others.

## How much the weights matter

Give the three positions weights a, b and c. The gap for the sum of cubes of weighted inputs is exactly **6abc**. Expanding the cube leaves only the term containing all three. Linear and quadratic terms cancel, and so does a fourth power centered at the midpoint of the eight inputs. The [plan](PLAN.md) extends this calculation to a group of positions that switch together on a fixed background.

For comparison, normalize each filter's weights to sum to one and take the mean over 27 starts. Values below are rounded.

| Filter at first reach | Mean cubic gap |
|---|---:|
| Half retention, newest at offset 6 | 0.0001110903 |
| Half retention, newest at offset 0 | 0.0000277726 |
| All seven equal | 0.0006478782 |
| Three rounds of averaging left and right | 0.0013020833 |
| Equal weights on 0, 4 and 6 only | 0.0082304527 |
| Drop any one of those three taps | 0 |

The equal three-tap filter is optimal among nonnegative normalized weights. Their product is at most 1/27, reached by splitting the whole weight equally between those taps. The fourfold change under reversal comes from moving the middle weight from 16/127 to 4/127 while keeping the product of the endpoint weights fixed.

## What different update rules see

Apply each of the 256 elementary cellular automata to both initial rings. All bits update together, each using its two neighbors and itself. At time zero each bit is still the original bit. The total number of ones first differs at update three for 51 rules, including 24 of the 64 left-right symmetric rules. Another 53 first see a gap later. The other 152 tie through update seven. Only 65 have different populations at update seven.

| Rule | X at update 3 | Y at update 3 | First gap | Gap at update 7 |
|---|---:|---:|---:|---:|
| 30 | 19 | 17 | 3 | −2 |
| 90 | 14 | 10 | 3 | 0 |
| 110 | 16 | 16 | 5 | −2 |
| 150 | 16 | 16 | 5 | −4 |
| 232 | 2 | 2 | None through 7 | 0 |

Rule 90 outputs one when its neighbors differ. After three steps it takes the parity at offsets 0, 2, 4 and 6. The path counts are 1, 3, 3 and 1, all odd. Offset 2 is empty on all eight exceptional words. The result is exactly the parity detector above. The signal can disappear again as information continues to propagate.

Across the full study 817 combinations detected a difference at the first possible update p, 1,956 first did so later, and 6,699 tied through the last tested update 2p+1. Many cases share the same local words. These counts describe this design only.

In the general family the middle switch changes all the interior even offsets together. For rule 90 the number of paths through this group is 2ᵖ−2, always even. The switch cancels. No general example showed a rule 90 difference at first reach.

| General family p | 3 | 5 | 7 | 9 | 11 | 13 | 15 | 17 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Rules detecting at p | 30 | 15 | 12 | 11 | 11 | 11 | 11 | 11 |
| Of these, symmetric rules | 13 | 10 | 9 | 9 | 9 | 9 | 9 | 9 |

The last five columns invite a further test. Ten rule numbers recur in all five, namely 26, 122, 146, 160, 161, 164, 181, 182, 218 and 250. The eleventh alternates between 151 and 22. These data leave open what happens for larger p.

## A stronger local signal can coexist with zero winding

The 36-slot reflection example has the same density as the 27-slot example. Its middle switch changes two positions. Equal weights give twice the cubic sum difference and 1.5 times the mean difference. Yet each ring has a reflection axis, under j ↦ 6−j for X and j ↦ 20−j for Y. A spatial reflection reverses winding. If the initial field and dynamics preserve the relevant reflection, a defined winding must equal its own negative and therefore vanish. The argument requires symmetric slot shapes and sampling, and does not assign a winding during a zero of the complex field.

Thus a first local signal, like the early response studied in [101](../101-contact/), cannot by itself establish a later net winding. [103](../103-neighborhoods/PLAN.md) tests how much signed information the wave dynamics retain.

## Reproduce

From the repository root run

```sh
python run.py 104
python -B experiments/104-detectors/check.py --details
```

The first command regenerates results separately. The second checks the reference tables with independent mask construction, packed-bit word counts, direct filtering and vectorized periodic updates. All comparisons are integer calculations except for the normalized mean reported in `filters.csv`.

* [words.csv](words.csv) gives the masks, exceptional words, threshold counts and assignment totals by gap from −4 through +4.
* [filters.csv](filters.csv) gives the filter weights by group, the total weight, raw moment differences and normalized mean gap.
* [ca.csv](ca.csv) gives the maximum absolute gap before p, predicted gap and actual populations at p, first detection (−1 if unseen through 2p+1) and final signed difference in the tested interval.
