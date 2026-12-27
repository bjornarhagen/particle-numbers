"""Certify four more launches. Fit exact word-count predictors on eight labels."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

import launch


CASES = {
    "A": (0, 1, 3, 9, 12, 22),
    "B": (0, 1, 3, 13, 19, 22),
    "C": (0, 2, 4, 9, 12, 18),
    "D": (0, 2, 4, 9, 18, 21),
}
MATCH = ("width name marks lags histogram distinct rank columns "
         "signed_weights absolute_weights winding any_signed any_absolute "
         "sum_signed sum_absolute")


def words(marks, width):
    pattern = "".join(str(int(j in marks)) for j in range(27))
    return Counter((pattern+pattern)[j:j+width] for j in range(27))


def basis(histograms):
    """Pick columns and rows giving a nonsingular minor."""
    pivots = {}
    columns = []
    for word in sorted(set().union(*histograms)):
        vector = [F(row[word]) for row in histograms]
        for i, old in pivots.items():
            vector = [a-vector[i]*b for a, b in zip(vector, old)]
        if any(vector):
            j = next(i for i, x in enumerate(vector) if x)
            pivots[j] = [x/vector[j] for x in vector]
            columns.append(word)
    return columns, list(pivots)


def solve(matrix, vector):
    """Gauss-Jordan on the chosen minor."""
    rows = [[*map(F, row), y] for row, y in zip(matrix, vector)]
    for i in range(len(rows)):
        k = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[k], rows[i] = rows[i], rows[k]
        rows[i] = [v/rows[i][i] for v in rows[i]]
        for j in range(len(rows)):
            if i != j:
                rows[j] = [u-rows[j][i]*v for u, v in zip(rows[j], rows[i])]
    return [row[-1] for row in rows]


def fit(width, histograms, cols, selected, labels):
    chosen = []
    for h in histograms:
        y = [v for v, g in zip(labels, histograms) if g == h]
        chosen.append(F(min(y)+max(y), 2))
    linked = chosen.copy()
    if width == 9:
        for a, b, c, d in ((0, 1, 6, 7), (4, 5, 2, 3)):
            correction = (chosen[a]-chosen[b]+chosen[c]-chosen[d])/4
            for j in (a, c):
                linked[j] -= correction
            for j in (b, d):
                linked[j] += correction
    matrix = [[h[k] for k in cols] for h in histograms]
    weights = solve([matrix[j] for j in selected], [linked[j] for j in selected])
    values = [sum(x*y for x, y in zip(w, weights)) for w in matrix]
    assert values == linked
    return chosen, values, weights


def series(seq):
    return " ".join(map(str, seq))


def matches(turns):
    # Reversing both grid layers sends slot j to 26-j.
    masks = CASES | {"R"+k: tuple(26-j for j in reversed(marks)) for k, marks in CASES.items()}
    wind = turns+[-m for m in turns]
    for width in range(7, 11):
        hist = [words(m, width) for m in masks.values()]
        distinct = len({tuple(sorted(h.items())) for h in hist})
        cols, rows = basis(hist)
        a, b, left = fit(width, hist, cols, rows, wind)
        c, d, right = fit(width, hist, cols, rows, list(map(abs, wind)))
        for i, (name, m) in enumerate(masks.items()):
            ordered = Counter((x-y) % 27 for x in m for y in m)
            frequencies = series(word+"="+str(count) for word, count in sorted(hist[i].items()))
            yield (width, name, series(m), series(ordered[j] for j in range(27)),
                   frequencies, distinct, len(cols), series(cols), series(left), series(right),
                   wind[i], a[i], c[i], b[i], d[i])


def main():
    # The staged copy of 119 provides the same arithmetic and record formats.
    if launch.HERE != Path(__file__).resolve().parent:
        raise RuntimeError("Use python run.py 121 to stage the driver.")
    launch.CASES = CASES
    controls, trials, profiles, states, cells = [], [], [], [], []
    for name in CASES:
        for bits in (128, 1536, 2048, 2560):
            control, result = launch.trajectory(name, bits)
            controls.append(control)
            if result is not None:
                row, history, end, patches = result
                trials.append(row)
                profiles.extend(history)
                states.extend(end)
                cells.extend(patches)
                print("121", name, "endpoint", row[:14], flush=True)
                break
        else:
            print("121", name, "no valid enclosure", flush=True)
    launch.save("trials", launch.TRIAL, trials)
    launch.save("envelope", launch.PROFILE, profiles)
    launch.save("states", launch.STATE, states)
    launch.save("patches", launch.PATCH, cells)
    launch.save("controls", launch.CONTROL, controls)
    ix = launch.TRIAL.split().index("winding")
    launch.save("matches", MATCH, matches([row[ix] for row in trials]) if len(trials) == 4 else [])


if __name__ == "__main__":
    main()
