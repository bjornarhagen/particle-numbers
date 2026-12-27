"""305. Quarter-cycle directions and exact probabilities of an adaptive observation."""
import cmath
import csv
from fractions import Fraction as F
from pathlib import Path


def phases():
    counts = range(2, 257)
    quadratic = {(-F(n*n, 4)) % 1 for n in counts}
    assert quadratic == {0, F(3, 4)}
    yield "quadratic", len(quadratic), 2, len(counts)
    for r in (F(1, 2), F(1), F(2)):
        directions = set()
        fit = []
        for n in counts:
            directions.add((r*(r-n)/2) % 1)
            # Compare sqrt(n²+R²) with n+1/(32R) at t=1/4.
            if n*n+r*r <= (n+1/(32*r))**2:
                fit.append(n)
        assert fit == list(range(min(fit), 257))
        yield str(r), len(directions), min(fit), len(fit)


def chance(center, width, low, high):
    """Fraction of the noise interval in the periodic target arc."""
    center %= 1
    length = sum(max(0, min(center+width, high+j)-max(center-width, low+j))
                 for j in range(-1, 3))
    return length/(2*width)


def branches(n, width):
    first = chance(-F(n*n, 4), width, F(3, 8), F(7, 8))
    thirds, fifths = (chance(-F(n*n, q), width, F(1, 2*q), 1-F(1, 2*q))
                      for q in (3, 5))
    return first, thirds, fifths, first*(thirds+fifths)/2


def decisions():
    def e(j):
        return cmath.exp(2j*cmath.pi*(j % 30)/30)

    for width in (F(1, 16), F(1, 8), F(3, 16)):
        rows = {n: branches(n, width) for n in range(2, 122)}
        weights = [sum(float(rows[r][-1])*e(-r*k) for r in range(2, 32))/30
                   for k in range(30)]
        for n, values in rows.items():
            assert values == rows[2+(n-2) % 30]
            spatial = sum(w*e(n*k) for k, w in enumerate(weights))
            assert abs(spatial-float(values[-1])) < 1e-10
            if n < 32:
                yield width, n, *values


def save(name, header, rows):
    with Path(__file__).with_name(name).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("phases.csv", "law distinct_directions first_within count_within", phases())
    save("decisions.csv", "error n continue yes_at_third yes_at_fifth yes", decisions())
    print("305 checked three angular error widths on 120 counts each")
