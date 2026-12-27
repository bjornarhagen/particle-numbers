"""337. Triangle integration for line slopes and exact finite residue menus."""
import csv
from fractions import Fraction as Q
from math import gcd
from pathlib import Path


BASE = Path(__file__).resolve().parent
WIDTHS = (Q(1, 5), Q(1, 4), Q(1, 3), Q(2, 5), Q(1, 2),
          Q(3, 5), Q(2, 3), Q(3, 4), Q(4, 5))


def line(a, b, length, scale, right):
    """Return q_s with common denominator for all the midpoints."""
    width = b*length
    v = width % scale
    area = width**2

    def integral(t):
        # Twice scale squared times the integral of T_(bL) up to t/scale.
        periods, x = divmod(t, scale)
        return (2*periods*area + (2*x*(area-v*v))//scale + v*v
                - max(v-x, 0)**2 + max(v+x-scale, 0)**2)

    values = [integral(a*t)-integral(a*(t-length)) for t in right]
    den = 2*a*area
    assert 0 <= min(values) and max(values) <= den
    assert values == values[::-1]
    return values, den


def estimate(width, band, m=1024):
    scale = 2*m*width.denominator
    length = 2*m*width.numerator
    right = [(2*j+1)*width.numerator for j in range(m)]
    # The uniform choice goes first. Later choices must beat it strictly.
    best = [(length, scale, None)]*m
    integers = best.copy()
    tested = 0
    for a in range(1, band+1):
        b = 1
        while a*b*b <= band:
            if gcd(a, b) == 1:
                tested += 1
                values, den = line(a, b, length, scale, right)
                for j, v in enumerate(values):
                    if v*best[j][1] < den*best[j][0]:
                        best[j] = v, den, (a, b)
                    if b == 1 and v*integers[j][1] < den*integers[j][0]:
                        integers[j] = v, den, (a, b)
            b += 1
    fixed = max(1-width**2, 2*(1-width)*max(width, 1-width))
    outside = (1-width)*max(1, 2*(1-width))
    simple = outside+width*(1-width)

    def score(choices):
        return outside+width*sum(1-Q(v, d) for v, d, _ in choices)/m

    midpoint = score(best)
    lower = midpoint-width/(4*m)
    upper = midpoint+width/(4*m)+1/(9*width*(band+1))
    selected = len({s for _, _, s in best})
    improvements = sum(v*q < w*d for (v, d, _), (w, q, _) in zip(best, integers))
    return (width, band, m, tested, fixed, simple, score(integers), midpoint,
            lower, upper, selected, improvements)


def arcs(p, width):
    """Partition the circle. Return masses, zero-arc flags, nonzero residues."""
    edges = {0, 1}
    for i in range(p):
        edges.add((Q(i, p)+width/2) % 1)
        edges.add((Q(i, p)-width/2) % 1)
    cuts = sorted(edges)
    for start, stop in zip(cuts, cuts[1:]):
        u = (start+stop)/2
        values = [i for i in range(1, p)
                  if (u-Q(i, p)+width/2) % 1 < width]
        yield stop-start, min(u, 1-u) < width/2, values


def feedback(p, q, width):
    # If the first coordinate misses the zero arc, all the reused settings tie.
    # Otherwise only positive differences outside the second zero arc matter.
    size = width.numerator*p
    scale = width.denominator*p
    kept = []
    for i in range(p):
        t = i*width.denominator
        kept.append(size-max(0, size-t)-max(0, size+t-scale))
    regions = [[Q(0)]*(p+1) for _ in range(2)]
    total = Q(0)
    choices = set()
    fresh = list(arcs(q, width))
    for mass, inside, values in arcs(p, width):
        count = len(values)
        if inside:
            reuse = [sum(kept[k*i % p] for i in values) for k in range(p)]
        else:
            reuse = [size*count]*p
        costs = [mass*v/(size*p*(p-1)*width) for v in reuse]
        separate = Q(0)
        for length, near, others in fresh:
            m = len(others)
            excess = Q(count*m, (p-1)*(q-1))-Q((count+inside)*(m+near), p*q)
            separate += length*max(0, excess)
        costs.append(mass*separate/width**2)
        for k, value in enumerate(costs):
            regions[inside][k] += value
        total += max(costs)
        choices.add(costs.index(max(costs)))
    outside, inside = regions
    fixed = [x+y for x, y in zip(outside, inside)]

    def winner(values):
        k = values.index(max(values))
        return k if k < p else "fresh"

    return (p, q, width, max(fixed), max(inside)+max(outside), total, winner(fixed),
            winner(inside), winner(outside), len(choices))


def save(name, header, rows):
    with (BASE / name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    save("limits.csv",
         "L H M slopes fixed uniform integers midpoint lower upper choices improved",
         (estimate(w, h) for w in WIDTHS for h in (32, 512)))
    save("feedback.csv",
         "p q L fixed regions full fixed_k inside_k outside_k choices",
         (feedback(p, q, w) for p, q in ((11, 13), (29, 31), (101, 103))
          for w in (Q(1, 4), Q(2, 5), Q(3, 4))))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
