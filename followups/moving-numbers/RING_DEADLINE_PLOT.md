# A small difference changes sign

Experimental figure · [Five-site setup](RING_ONE_TIME.md) · [Crossing proof](RING_BLIND_DEADLINE.md) · [Verifier](ring_deadline_plot.py) · [Control](ring_deadline_plot_check.py)

![Expected difference per million launches. The second rule gives about 14.67 fewer single survivors at time two and 12.51 more at time eight.](ring-deadline.svg)

Both probabilities rise with time. The graph subtracts the first from the second. At time two both are close to 4%, so the difference is hard to see by plotting them directly. The line crosses zero near 3.331545. At that deadline the question “Is just one particle left?” loses all power to distinguish these rules.

The points come from the five-site calculation with unit rates, full retention and the placement [Y₊ Y₊][a][E]. We connect 201 values spaced by 0.05 with straight segments, adding the certified crossing at the displayed precision. The control checks each sample against rational bounds. The [proof](RING_BLIND_DEADLINE.md) establishes the crossing between samples. The expected difference per million is a probability scale, without any implication that one million launches suffice.

Run the verifier with `--svg` to emit the plot to standard output. The displayed file uses no external images or scripts.
