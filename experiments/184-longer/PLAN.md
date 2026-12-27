# 184 · Why can later interactions leave the turns unchanged?

Extend [154](../154-patterns/) to rings with **constant** group spacing g=15,16,17 or 18 and arbitrary orientations. At offset zero in each g-slot block put either 0,2,6 (+) or 0,4,6 (−). Use the exact grid and calibrated pulse of [119](../119-launch/). Keep the original reference density 2/9 even when the number of pulses per slot changes.

## Forecasts before launch

For k groups with m forward, predict

    W(t) = (2m−k) U(t)

at every integer tick through 6,000 for all orders. Here U is the 0,2,6 history of [124](../124-triples/), ending in +1. This is known through 2,100 by [148](../148-mixed/) and through 6,000 at g=14 by 154. Test the extension separately from permanence. It would also give longer use of the orientation reading of [169](../169-probe/) at these fixed spacings.

For each of the four new spacings launch the following three rings.

| Cycle | Groups | Predicted permanent turns |
| --- | ---: | ---: |
| + | 1 | +1 |
| +++− | 4 | +2 |
| ++−− | 4 | 0 |

Test [115](../115-protect/) and [125](../125-limits/) at time 150 on all twelve. Predict success for protection and convergence. The g=15 single-group ring is a **repetition control**. Its doubled ring has already run as case 15 of [136](../136-approach/). Compare all signed zero cells modulo the new length, both rounded terminal layers and the doubled center energy. Compare the single-group lists through 2,100 against the corresponding [139 sectors](../139-contact/sectors.csv) at all four spacings.

## Cover every order

Use [154's four-sign comparison](../154-patterns/PLAN.md#covering-every-local-arrangement). The fourth reference cycle +− comes from 148. Keep both boundary bonds in the list with unit counts in the comparison and half weight in the net history and gradient sum. Predict full agreement, through 6,000, of the signed cell lists of each four-sign word with the template for its two central signs. The ++ template now comes from the new single-group ring. Use its reflection for −− and the alternating ring for unlike signs. Shift by one slot as in 154 and predict no hits. Predict that at every tick the weighted net change through that time equals the mean of the two central signs times U. Summing proves the proposed history. A location error can reject the stronger prediction even if the history holds.

Require the amplitude and precision checks of 154. Distance to any outside difference is at least 256g−448≥2,880 throughout a sector, giving the same 2⁻³⁰⁰ bound. Apply the same energy maximization over cyclic four-sign windows for each class (g,k,m), k≤32. Predict protection of **all orders through k=4** for each spacing. Retain failed bounds. They show a limit of the test and need not indicate an actual winding change. Success on an individual ring also covers periodic repetitions.

## Is the extra activity symmetric?

Analyze all 16 sector histories for each g from **13 through 18**. The g=13,14 comparisons use the existing 154 references as retrospective controls. At 13, like groups already have an unpaired event at 1,593. At 14 the net contribution agrees with the isolated history but the cell counts allow extra events. We will test a reason that activity across the gap could cancel, even between groups that face the **same** way.

Use H=128g grid spacings per sector here. Write j=447+r for a bond, 0≤r≤H. Reflection about the middle of the gap carries r to H−r and reverses winding changes. Write s=min(r,H−r).

1. Compare against the **isolated** nearest group, with its orientation, on the 27-slot reference. Count events on its nearer half-sector. Place the isolated bond indices in the range [447−H/2,447+H/2] relative to that group's start and check that all events fit strictly inside. Reflection of a single group sends j to 894−j and flips the sign. Check boundary weights separately. Every nonshared pulse site, including repetitions, has distance at least

       d₁ = H−448−s

   from the endpoints of the target bond. For example when r≤H/2 the next group starts at H. The previous ends no later than −H+895. The site j+1 is no farther right than 448+r, giving the stated minimum.
2. Compare a reference wave to **its own reflection across the gap**. In slot coordinates reflection sends slot i to g+6−i. Both launches have marks at 6 and g and agree on every slot from 5 through g+1. Possible differing sites end at 639 on the left and start at H+256 on the right. This gives a distance bound

       d₂ = s−192.

   When this is nonpositive, discard this comparison. If it succeeds, the signed multiplicity of the event must match the opposite sign at H−r. This uses the symmetric sampled pulse and identical background on the entire grid. It does not require the orientations of the groups to reverse into themselves.

At tick t a comparison passes the [139 estimate](../139-contact/PLAN.md#why-a-local-transfer-proof-might-work) if both squared amplitude ceilings are at most 16 and

    2 · 2⁻ᵈ · (1289/711)^(t/2) < 2⁻⁴¹.

The inequality is uniform for the four corners. With the [119](../119-launch/) error allowance this transfers both signed events and empty cells. Since max(d₁,d₂)≥H/2−320=64(g−5), there is an explicit time through which at least one comparison works **everywhere**. Report the last tick guaranteed by this worst distance. It is a lower bound on when a violation can begin. Past that tick test the distances separately for each event.

* Predict every signed cell in the isolated templates transfers by the first bound, also for g=13,14. Every remaining signed event must be outside those templates. Require direct agreement wherever a bound passes.
* For g=15 through 18 predict that every extra event has its opposite sign at the reflected position on the same tick, and separately that d₂ **guarantees** this pairing. Test first on like signs and then on unlike signs. If there are no extra events report zero opportunities. A failed guarantee with a measured match is distinct from a missing partner. The two claims concern the geometric rule for an isolated pair, regardless of why the amplitude stays small.
* For the g=13 contrast predict the known imbalance at 1,593 is outside both guarantees and lacks a reflected partner. For g=14 test both guarantees and pairing without a directional prediction.
* Partner counts concern the extra events alone. To infer this cancellation from a verified d₂ bound, check as well that its reflected cell has no isolated-template contributions. If every isolated cell transfers and every remaining event cancels, the isolated history formula follows without summing fitted corrections.

## Records

Try the same 128-bit control then 1,536, 2,048 and 2,560 bits as 154, stopping at the first success per launch. Save its five launch tables, `sectors.csv` and `bounds.csv`. Save `contacts.csv` with sector template and extra counts, pairing failures, clearances and time guarantees. Keep each spacing separate. Full verification requires all new launches independently replayed along with the dependencies 124, 136, 139, 148 and 154. Audit the distances, signed lists, repetition, energy bounds and maximizing cycles separately. A missed precision, transfer or energy condition withdraws the dependent guarantee. No variable-spacing claim beyond the previous studies is made.
