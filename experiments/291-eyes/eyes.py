"""291. Compare allowed directions on a pure winding using rational enclosures."""
import csv
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
S = 30 * 10**18  # units in one turn
A = (3*S - isqrt(5*S*S)) // 2  # within one unit of S times (3 - sqrt(5))/2
VIEWS = {
    "half": (S//2,),
    "wheel": (S//2, S//3, S//5),
    "a": (A,),
    "a_2a": (A, 2*A),
    "a_opposite": (A, A + S//2),
}


def decimal(units):
    return f"0.{(units*10**9 + S//2)//S:09d}"


def gap(positions, h):
    # The distance to the nearest integer and maximum are both 1-Lipschitz.
    center = max(min(h*x % S, -h*x % S) for x in positions)
    uncertainty = 2*h
    low, high = max(0, center - uncertainty), center + uncertainty
    assert (low <= S//16) == (high <= S//16)
    assert decimal(low) == decimal(high)
    return decimal(high) if high <= S//16 else None


def sieve(limit):
    prime = [False, False] + [True] * (limit-1)
    for p in range(2, isqrt(limit)+1):
        if prime[p]:
            for n in range(p*p, limit+1, p):
                prime[n] = False
    return prime


def scan(prime):
    views, twins = [], []
    for name, positions in VIEWS.items():
        hits = {}
        period = 0
        for h in range(1, 4097):
            distance = gap(positions, h)
            if distance is None:
                continue
            hits[h] = distance
            if gcd(period, h) != period:
                period, reached = gcd(period, h), h
        views.append((name, min(hits), len(hits), period, reached))
        for p in range(11, 98):
            if prime[p]:
                for step, limit in [(2, 256), (30, 4096)]:
                    twin = next(((p+h, h, d) for h, d in hits.items()
                                 if h <= limit and h % step == 0 and not prime[p+h]),
                                (None, None, None))
                    twins.append((name, p, step, *twin))
    return views, twins


def bounds(prime):
    for m in range(1, 4):
        size = 4**m
        positions = [S//4**j for j in range(1, m+1)]
        for limit in (size, size+1):
            directions = {n: [n*x % S for x in positions] for n in range(1, limit+1)}
            distances = {}
            for p, q in combinations(directions, 2):
                arcs = [abs(a-b) for a, b in zip(directions[p], directions[q])]
                distances[p, q] = max(min(x, S-x) for x in arcs)
            for tenths in (448, 450):
                shared = [(p, q) for (p, q), d in distances.items() if 3600*d <= 2*tenths*S]
                first = shared[0] if shared else (None, None)
                yield (m, limit, f"{tenths//10}.{tenths%10}", decimal(min(distances.values())),
                       len(shared), *first, sum(prime[p] != prime[q] for p, q in shared),
                       sum(q == p+1 for p, q in shared))


def save(name, header, rows):
    with (HERE / name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    labels = sieve(4096+97)
    views, twins = scan(labels)
    save("views.csv", "view first_gap overlaps gcd reached_at", views)
    save("twins.csv", "view prime same_mod composite gap max_turns", twins)
    save("bounds.csv", "sensors last error_deg closest_turns overlaps first second "
         "opposite_labels consecutive", bounds(labels))
    print("291 views", len(views), "challenges", len(twins),
          "misses", sum(row[3] is None for row in twins))
