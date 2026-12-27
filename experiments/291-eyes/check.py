"""291. Verify saved readings using integer squares and differences of counts."""
import argparse
import csv
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def compare(name, header, expected):
    with (HERE / name).open(newline="") as f:
        table = csv.reader(f)
        assert next(table) == header.split()
        for row, values in zip(table, expected, strict=True):
            assert row == list(map(str, values)), (name, row, values)


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def overlap(name, h):
    """Return the largest distance in billionths of a turn for compatible pairs."""
    if name in ("half", "wheel"):
        return 0 if h % (2 if name == "half" else 30) == 0 else None
    if name == "a_opposite" and h % 2:
        return None
    # d = |b - h sqrt(5)| / 2 for the integer b nearest h sqrt(5)
    # of parity h. For both a and 2a to pass we need d <= 1/32.
    b = isqrt(5*h*h)
    b += (h-b) % 2
    scale = 2 if name == "a_2a" else 1
    t = 8*scale
    if (t*b-1)**2 <= 5*(t*h)**2 <= (t*b+1)**2:
        # Nearest integer to (B - sqrt(X))/2 is (B - floor(sqrt(X)))//2
        # for nonsquare X. Take the magnitude after rounding.
        u = scale * 10**9
        return abs((b*u - isqrt(5*(h*u)**2)) // 2)
    return None


def check(details):
    views, twins, bounds = [], [], []
    periods = {"half": 2, "wheel": 30, "a": 1, "a_2a": 1, "a_opposite": 2}
    for name, period in periods.items():
        hits = [h for h in range(1, 4097) if overlap(name, h) is not None]
        assert gcd(*hits) == period
        first = next(i for i in range(1, len(hits)+1) if gcd(*hits[:i]) == period)
        views.append((name, hits[0], len(hits), period, hits[first-1]))
        for p in filter(prime, range(11, 98)):
            for step, limit in ((2, 256), (30, 4096)):
                found = ("", "", "")
                for c in range(p+step, p+limit+1, step):
                    if not prime(c):
                        d = overlap(name, c-p)
                        if d is not None:
                            found = c, c-p, f"0.{d:09d}"
                            break
                twins.append((name, p, step, *found))
        if details:
            print(name, "period", period, "first shared gap", hits[0],
                  "misses", [r[1:3] for r in twins if r[0] == name and not r[3]])
    compare("views.csv", "view first_gap overlaps gcd reached_at", views)
    compare("twins.csv", "view prime same_mod composite gap max_turns", twins)

    for m in (1, 2, 3):
        size = 4**m
        assert 3600**m // 896**m == size
        for last in [size, size+1]:
            for error in ("44.8", "45.0"):
                count = label = adjacent = 0
                for h in range(1, last):
                    # At 45 degrees each base-four residue must lie in
                    # the closed first or last quarter of its circle.
                    fit = all(h % 4**j <= 4**(j-1) or h % 4**j >= 3*4**(j-1)
                              for j in range(1, m+1))
                    if fit and (error == "45.0" or h == size):
                        if not count:
                            first = 1, 1+h
                        count += last-h
                        adjacent += (last-h) * (h == 1)
                        label += sum(prime(n) != prime(n+h) for n in range(1, last-h+1))
                if error == "44.8":
                    assert count == last-size
                else:
                    assert adjacent == last-1
                nearest = "0.250000000" if last == size else "0.000000000"
                bounds.append((m, last, error, nearest, count,
                               *(first if count else ("", "")), label, adjacent))
    compare("bounds.csv", "sensors last error_deg closest_turns overlaps first second "
            "opposite_labels consecutive", bounds)
    print("291 checked", len(views), "views,", len(bounds), "ranges,",
          len(twins), "challenges,", sum(not row[3] for row in twins), "misses")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    args = argparse.ArgumentParser()
    args.add_argument("--details", action="store_true")
    check(args.parse_args().details)
