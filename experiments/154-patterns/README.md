# 154 · Changing orientations at constant spacing

**Only the number of forward groups matters for winding through tick 6,000.** Write k for the number of groups and m for the number facing forward. Use U(t) for the winding of the isolated 0,2,6 launch in [124](../124-triples/). Then at every tick

    W₁₃(t) = (2m−k) · (U(t)−[t≥1593]),
    W₁₄(t) = (2m−k) · U(t).

This holds for any k and every cyclic arrangement. At the last tick the two formulas give 0 and 2m−k respectively. Permanent winding requires an additional argument. The [prediction through k=6](PLAN.md#predictions-before-launch) held for both spacings.

## Why four neighboring groups?

Use the same orientation convention and fixed wave as [148](../148-mixed/). Place groups exactly g slots apart. Each + has marks at offsets 0,2,6 and each − at 0,4,6. We consider two separate families — constant spacing 13 or constant spacing 14. Vary signs in either family as desired. Varying both signs and spacings together remains outside this test.

A sector starts in one group and ends in the next. The two groups at the ends determine the proposed winding contribution. For a stronger guarantee we also match the preceding and following groups. Four signs give 16 possible words. There is no need to launch 16 rings per spacing.

| Reference cycle | Four-sign words, including their reflections |
| --- | --- |
| + | ++++, −−−− |
| +− | +−+−, −+−+ |
| ++−− | ++−−, +−−+, −−++, −++− |
| +++− | All four placements of one minus or one plus |

Reflection reverses all four positions and flips each sign. The first row uses [139](../139-contact/) and the second uses 148. Two new launches per spacing complete the table.

At every site in the sector the first possible launch difference beyond these four groups is at least 2,880 grid steps away. The [weighted comparison](PLAN.md#covering-every-local-arrangement) leaves a field error below 2⁻³⁰⁰ up to tick 6,000. Thus the reference supplies the whole signed list of occupied cells and guarantees all other cells are empty. Differences can still occur within a cell.


All 1,408 signed entries at spacing 13 and 1,392 at spacing 14 match the templates using just the two central signs. Shifting a template by one slot matched zero entries. These are counts across sectors, with reflected copies and shared boundaries included. The weighted sum at every tick agreed with the corresponding single-group history times the mean of the two central signs. Summing over sectors counts each sign once, proving the two formulas above.

## Keeping cuts symmetric

Each sector starts and ends at the midpoint of a grid bond, halfway through slot 3 of the corresponding group. Count each boundary bond with half weight. This convention works for the signed event count and the gradient energy alike. It commutes with reflection. The kinetic and potential energy belong to sites strictly inside those cuts and take full weight.

For each sector we bound the energy at time 150 with the rounded reference values. Both endpoints of every gradient pair come from the **same** sector reference. Adjacent sectors can use slightly different values on their shared bond. Each covers the true endpoints independently and the two half weights restore the full contribution.

For k groups, m of them forward, maximize the sum of [sector upper bounds](sectors.csv) over all cyclic orders. Appending a sign to the previous three supplies one four-sign word. Its second sign counts as the current group. Requiring the starting and ending three signs to agree restores exactly the cyclic condition. The [largest upper bounds](bounds.csv) are checked independently by enumerating short words and working backwards from the closing signs on longer words.

This tests the [115 protection criterion](../115-protect/) with a bound valid for every order at fixed spacing, length and number of forward groups. A failed test cannot establish a subsequent winding change. Any protected word extends to its periodic repetitions by uniqueness.


| Spacing | Direct test passes | Additional midpoint passes | Neither | Complete through k |
| ---: | ---: | ---: | ---: | ---: |
| 13 | 472 | 61 | 27 | 31 |
| 14 | 38 | 27 | 495 | 6 |

Each row covers 560 classes with 1 ≤ k ≤ 32 and 0 ≤ m ≤ k. At spacing 13 the only failures are k=32 with 3 ≤ m ≤ 29. At 14 failures start at k=7, m=2 through 5. The count measures what the uniform energy test can certify. Some individual words in failed classes still have protection, including repetitions of shorter protected cycles.

## The energy distinguishes two orders

Both ++−− and +−+− have zero winding at every tick. The alternating word has lower energy at both spacings. Summing sector centers with error bounds below 4 × 10⁻⁹ including display rounding gives

| Spacing | ++−− | +−+− |
| ---: | ---: | ---: |
| 13 | 0.102570691 | 0.102184327 |
| 14 | 0.400704662 | 0.128386088 |

The four new launches (+++− and ++−− at each spacing) also passed the separate [125 convergence test](../125-limits/). The permanent turns were 0 for both at spacing 13 and +2, 0 respectively at spacing 14.

## Verification

Run `python run.py 154` at the project root. Audit the energy and event tests with `python -B experiments/154-patterns/check.py --details`. Add `--replay` to reconstruct the four new launches independently. Verification from launch also uses full replays of [124](../124-triples/), [139](../139-contact/) and [148](../148-mixed/). See [119](../119-launch/) and [125](../125-limits/) for the [trial table](trials.csv) conventions.
