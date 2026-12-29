# Can one wave give four different answers?

[Project](../../README.md) · [Proofs](MATH.md) · [Run the demo](demo.py)

Imagine a clock with one hand at **every point** on its rim. At the start all hands have length one. Walk around the rim and count the net turns of the hands’ direction. One turn counterclockwise counts as +1. One clockwise counts as −1. If any hand has length zero its direction is missing, so we skip the reading. Zero turns is a valid answer.

Let the whole pattern evolve under the [free ring equation](../../SHADOWS.md#one-view-of-many-waves). A **revival** is the time it takes the evolution operator to return to the identity. We read the same quantity each time. No hand gets reset.

| Fraction of a revival | Start | 1/16 | 3/16 | 5/16 | 7/16 |
|---|---:|---:|---:|---:|---:|
| All hands initially parallel | 0 | 0 | 0 | 0 | 0 |
| Default example | 0 | +1 | −1 | +2 | 0 |

At those four waits you can pick **any four integers** and build a single starting pattern with zero net turns that gives those answers. The trick is to split the rim into eight sectors. In matching sections of the sectors we draw a little pattern that contributes one turn at just one of the four waits. Draw it backwards for minus one. Put sections side by side to add their contributions.

The choices live in the initial directions. Encoding larger answers takes more sections or finer detail. In programming terms, this is a way of storing data with time as the address. The experiment gives no evidence of a faster calculator.

## Move the times and the rule changes

Start a different wave, again with all hands of length one. Suppose we see this.

| Fraction of a revival | Start | 1/8 | 1/4 | 3/8 |
|---|---:|---:|---:|---:|
| Net turns | 2 | 5 | ? | ? |

The first two readings force **both missing entries**. We gained three turns at one eighth, so we must lose three relative to the start at three eighths. That gives **−1**. And somewhere on the rim at exactly a quarter, a hand must have length zero. The quarter reading is **undefined**.

This time we did not put a balancing instruction in the reader. The restriction follows from the motion and the equal starting lengths. Both examples use the same equation. The [proofs](MATH.md) show why the choice of times matters.

## Try it

Run from this folder with Python 3.12 and assertions enabled.

```sh
python3 -B demo.py
python3 -B demo.py 2 -1 0 1
python3 -B demo.py --test
```

The four numbers select the future readings in order. The program limits their total absolute value to 128. It builds the wave, calculates shifted copies, then counts the turns of the resulting arrows. The last column gives the shortest **sampled** arrow. The proof covers the gaps between samples for this design. A general wave can make extra turns between samples.

The built-in test measures eight signed building blocks, checks their sums for 625 choices and runs four complete examples.

With NumPy installed, `python3 -B check_demo.py` evolves the full sample arrays in frequency space. It tries all 625 choices from −2 through 2 and checks the separate eighths example. This follow-up uses AI-assisted written proofs and numerical checks. It has no external peer review. See the [method credits](../../SOURCES.md#wave-clock).
