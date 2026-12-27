# 174 · A turn count from six signed copies

**Add three shifted copies of the original push and subtract three
others.** The imaginary part of the resulting wave's spatial mean at
tick two reports the winding of the **original** launch at tick 2,100,
on the group family of [148](../148-mixed/). All six coefficients have
magnitude one.

| Offset ahead in slots | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Copies | +1 | +1 | 0 | +1 | 0 | 0 | 0 | −1 | 0 | −1 | −1 |

This uses a modified launch with the same gain **per copy** as in
[169](../169-probe/). The energy of the combined push can change.
A filter from that study used an irrational coefficient on ten slots.
Allowing one more slot removes even the need to scale individual copies.

## Why these offsets?

On a ring with marks x_i, form

    y_i = x_i + x_{i+1} + x_{i+3} − x_{i+7} − x_{i+9} − x_{i+10}.

The weights add to zero. They remove the shared background and the
linear contribution to the mean. The [nonlinear wave calculation](../169-probe/PLAN.md#why-tick-two)
then gives the imaginary part I as a known positive constant K times

    Z = −(1/6) Σ_i y_i³.

Each y_i is an integer and y_i³−y_i is divisible by six. Since the y_i
sum to zero, Z is an integer on **any** binary input. Its interpretation
as a future winding requires the special groups and the separate
dynamics proof.

Each group has a first mark, a second at offset two or four and a third
at six. Starts are from eleven to eighteen slots apart. Marks one or
three slots apart are impossible.

* Reversing the list of coefficients changes its sign. The terms in the
  cube that use one or two positions are unchanged in total by reversal.
  Thus their net contribution is zero.
* Of twenty ways to choose three different nonzero coefficients, fourteen
  require a pair at distance one or three. Six remain.
* The triples (1,3,7), (1,3,9) and (1,3,10) each have two plus signs
  and one minus. Each contributes +1 per occurrence after summing all
  six orderings and multiplying by −1/6. Their three reflections give
  −1 each.

Subtract one from each offset in the three positive triples. They give
exactly the shapes (0,2,6), (0,2,8), (0,2,9). Subtract the reflected
counts to get Z=c₆+c₈+c₉. By [148](../148-mixed/README.md#reading-the-result-from-ten-slot-counts)
that is the winding at tick 2,100 for this family. The original turn
can become permanent on some inputs. The general proof ends at that
tick.

## Could we do it with fewer copies?

For weights −1, 0 and +1 summing to zero, the [census](census.csv)
tested all widths through eleven consecutive slots. Fix the first
nonzero coefficient to +1 and omit empty positions at the two ends.
Allow any nonzero overall conversion factor common to all rings.

| Slots spanned | Candidates | Odd under reversal | Work on all single groups | Work on all arrangements |
|---|---:|---:|---:|---:|
| 2 through 9 | 1,016 | 80 | 0 | 0 |
| 10 | 1,891 | 81 | 0 | 0 |
| 11 | 5,443 | 81 | 1 | 1 |

The [only solution](filters.csv) among all 8,350 is the one at the top.
The [finite test](PLAN.md#a-test-for-all-orders-and-lengths) works
because every eleven-slot measurement involves at most two neighboring
groups. In a closed list, forward-to-reverse changes occur as often as
reverse-to-forward changes. One implementation compared all local
contributions and another compared complete one- and two-group rings.

The [six-copy lower bound](PLAN.md#how-few-copies) has a short
explanation. Comparing forward with reverse groups at spacings fifteen,
thirteen and twelve forces three disjoint sets of at least two
three-position contributions each. Four copies provide only four
triples. Balance requires an even number of copies. The bound concerns
these widths and these allowed weights.

## Where it fails

Deleting the pair at offsets 0 and 10 left the two 69-slot rings tied
at one, losing their distinction between zero and two turns. Deleting
either other reflected pair left both tied at zero. On a ring outside
the family with just marks 0,1,3 on 27 slots the full probe gives −1,
although all three target counts vanish. See the [controls](probes.csv).
We have no winding prediction for this outsider.

For the 69-slot comparison the spacing K between consecutive integer
outputs in I lies between 10⁻⁷ and 2×10⁻⁷. Rounding I to seven decimal
places suffices for those rings. Six places round both answers to zero.
The spacing here exceeds that of the golden filter by the golden ratio
simply because that filter's scale factor was its reciprocal. The
integer formula works without it.

Run `python run.py 174` from the project root and verify with
`python -B experiments/174-integer/check.py`. The check uses the
equation for the mean at tick two. It does not replay the long wave
trajectories of the earlier studies.
