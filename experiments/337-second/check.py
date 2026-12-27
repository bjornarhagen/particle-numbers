"""337. Check the slope integrals by periodic cubics and the menus by overlaps."""
import argparse
import csv
from fractions import Fraction as Q
from math import gcd, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
WIDTHS = tuple(Q(t) for t in "1/5 1/4 1/3 2/5 1/2 3/5 2/3 3/4 4/5".split())


class Score:
    def __init__(self):
        self.hits = 0
        self.misses = []
        self.open = []

    def test(self, key, name, agree, passed):
        if not agree:
            self.open.append((key, name))
        elif passed:
            self.hits += 1
        else:
            self.misses.append((key, name))


def saved(name, fields):
    with (HERE / name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == fields.split()
        return iter(list(reader))


def profiles(width, band, m):
    # The cubic table stores 2 D^3 P({t/D}) on this grid.
    length = 2*m*width.numerator
    scale = 2*m*width.denominator
    cubic = [r*(scale-r)*(scale-2*r) for r in range(scale)]
    slopes = sorted((a, b) for b in range(1, isqrt(band)+1)
                    for a in range(1, band//(b*b)+1) if gcd(a, b) == 1)
    info = []
    for a, b in slopes:
        c = b*length
        denom = 12*scale*a*c*c
        info.append((a, b, c, denom, 12*c*c*a*length))
    selected = set()
    improved = 0
    integer_sum = best_sum = Q(0)
    for i in range(m):
        start = (2*i+1)*width.numerator-length
        best_num = int_num = length
        best_den = int_den = scale
        slope = None
        for a, b, c, den, base in info:
            u = a*start % scale
            v = a*(start+length) % scale
            num = (base + 2*(cubic[v]-cubic[u])
                   - cubic[(v+c) % scale] - cubic[(v-c) % scale]
                   + cubic[(u+c) % scale] + cubic[(u-c) % scale])
            assert 0 <= num <= den
            if b == 1 and num*int_den < int_num*den:
                int_num, int_den = num, den
            if num*best_den < best_num*den:
                best_num, best_den = num, den
                slope = a, b
        selected.add(slope)
        improved += best_num*int_den < int_num*best_den
        integer_sum += Q(int_num, int_den)
        best_sum += Q(best_num, best_den)
    fixed = (1-width)*max(1+width, 2*(1-width))
    simple = (1-width)*max(2-width, 1+width)
    integer = simple+width*(width-integer_sum/m)
    value = simple+width*(width-best_sum/m)
    lower = value-width/(4*m)
    upper = value+width/(4*m)+1/(9*width*(band+1))
    assert value >= integer >= simple >= fixed
    if width in (Q(1, 3), Q(1, 2), Q(2, 3)):
        assert improved == 0 and value == integer
    return (width, band, m, len(info), fixed, simple, integer, value, lower,
            upper, len(selected), improved)


def limits(score, details):
    rows = saved("limits.csv",
                 "L H M slopes fixed uniform integers midpoint lower upper choices improved")
    bounds = {}
    example = False
    all_agree = True
    for width in WIDTHS:
        for h in (32, 512):
            row = profiles(width, h, 1024)
            agree = next(rows) == list(map(str, row))
            case = str(width), h
            score.test(case, "slope values", agree, True)
            if details:
                print("L, H", *case, "fixed, uniform, midpoint, interval",
                      *(f"{float(row[k]):.7f}" for k in (4, 5, 7, 8, 9)),
                      "selected, improved", *row[10:])
            if h == 32:
                first, valid = row[7], agree
            else:
                fixed, mid, low, high = row[4], row[7], row[8], row[9]
                assert mid >= first and high-low < Q(1, 800)
                score.test(case, "strict over uniform", agree, low > row[5])
                score.test(case, "smaller band enough", agree and valid, mid == first)
                example |= row[-1] > 0
                all_agree &= agree
                bounds[width] = fixed, low, high, agree
    assert next(rows, None) is None
    score.test("large band", "some noninteger improvement", all_agree, example)
    return bounds


def cells(p, width):
    """Bit i says that residue i fits this segment. Segment mass is size/scale."""
    size = width.numerator*p
    step = 2*width.denominator
    scale = step*p
    points = sorted({(step*i+s*size) % scale for i in range(p) for s in (-1, 1)})
    result = []
    for start, end in zip(points, points[1:]+[points[0]+scale]):
        mask = sum(1 << i for i in range(p) if (start+size-i*step) % scale < 2*size)
        result.append((mask, end-start))
    return result, scale


def overlap(p, q, width):
    first, period = cells(p, width)
    other, period_q = cells(q, width)
    converted = []
    for k in range(p):
        # Invert the second arc separately at each setting k, including zero.
        positions = [1 << (k*i % p) for i in range(p)]
        cuts = []
        for mask, length in first:
            keep = sum(1 << i for i, bit in enumerate(positions) if bit & mask)
            cuts.append((keep, length))
        converted.append(cuts)
    inside, outside = [Q(0)]*(p+1), [Q(0)]*(p+1)
    best = Q(0)
    chosen = set()
    for mask, length in first:
        mass = Q(length, period)/width**2
        shared = []
        for cuts in converted:
            total = 0
            for keep, size in cuts:
                joint = mask & keep
                count = joint.bit_count()
                total += size*min(p*(count-(joint & 1)), (p-1)*count)
            shared.append(mass*total/(p*(p-1)*period))
        total = 0
        for cover, size in other:
            a, b = mask.bit_count(), cover.bit_count()
            total += size*min(p*q*(a-(mask & 1))*(b-(cover & 1)),
                              (p-1)*(q-1)*a*b)
        shared.append(mass*total/(p*q*(p-1)*(q-1)*period_q))
        target = inside if mask & 1 else outside
        for k, item in enumerate(shared):
            target[k] += item
        best += min(shared)
        chosen.add(shared.index(min(shared)))
    fixed = [v+w for v, w in zip(inside, outside)]

    def pick(values):
        i = values.index(min(values))
        return "fresh" if i == p else i

    return (p, q, width, 1-min(fixed), 1-min(inside)-min(outside), 1-best,
            pick(fixed), pick(inside), pick(outside), len(chosen))


def feedback(score, bounds, details):
    rows = saved("feedback.csv", "p q L fixed regions full fixed_k inside_k outside_k choices")
    for p, q in ((11, 13), (29, 31), (101, 103)):
        for width in (Q(1, 4), Q(2, 5), Q(3, 4)):
            row = overlap(p, q, width)
            fixed, simple, full = row[3:6]
            assert 0 <= fixed <= simple <= full <= 1
            case = p, q, str(width)
            agree = next(rows) == list(map(str, row))
            score.test(case, "feedback", agree, full > fixed)
            if details:
                print("Finite", *case, "scaled TVs", *(f"{float(p*v):.7f}" for v in row[3:6]),
                      "settings and choices", *row[6:])
            if p == 101:
                exact, low, high, valid = bounds[width]
                score.test(case, "regions", agree, full > simple)
                tol = Q(1, 20)
                score.test(case, "fixed limit", agree and valid, abs(p*fixed-exact) <= tol)
                success = max(abs(p*full-low), abs(p*full-high)) <= tol
                failure = p*full < low-tol or p*full > high+tol
                score.test(case, "full limit", agree and valid and (success or failure), success)
    assert next(rows, None) is None


def check(details):
    score = Score()
    bounds = limits(score, details)
    feedback(score, bounds, details)
    print("337 checked 18 finite slope approximations and nine finite feedback menus.")
    print("Hits", score.hits)
    print("Misses", len(score.misses), score.misses)
    print("Unresolved", len(score.open), score.open)
    if score.open:
        raise SystemExit("Resolve the open comparisons before interpreting them")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
