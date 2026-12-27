"""345. Check direct intersections of arcs and exact distances at integer ticks."""
import argparse
import csv
from fractions import Fraction as Q
from math import ceil, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent


class Score:
    def __init__(self):
        self.hits = 0
        self.missed = []
        self.open = []

    def test(self, key, label, resolved, correct):
        if not resolved:
            self.open.append((key, label))
        elif correct:
            self.hits += 1
        else:
            self.missed.append((key, label))


def saved(filename, columns, count):
    entries = {}
    with (BASE/filename).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == columns.split()
        for row in reader:
            assert len(row) == len(columns.split())
            key = tuple(row[:4])
            assert key not in entries
            entries[key] = row[4:]
    assert len(entries) == count
    return entries


def words(length):
    if length == 0:
        yield ""
    else:
        for prefix in words(length-1):
            yield prefix+"0"
            yield prefix+"1"


def shared():
    # The rational and irrational coefficients of successive odd powers of 1+√2.
    pairs = [(2, 1), (38, 17)]
    assert all(n**2+1 == 5*r**2 for n, r in pairs)
    yield "first", pairs
    chain = []
    n = r = 1
    for length in range(1, 9):
        for _ in range(2):
            n, r = n+2*r, n+r
        assert n**2+1 == 2*r**2
        chain.append((n, r))
        if length >= 2:
            yield "chain", chain.copy()


def intersections(pairs, word, width):
    pieces = [(Q(0), Q(1))]
    for (_, r), bit in zip(pairs, word):
        b = Q(int(bit), 2)
        new = []
        for lo, hi in pieces:
            start = ceil(r*lo-b-width)
            stop = floor(r*hi-b+width)
            for j in range(start, stop+1):
                left = max(lo, (j+b-width)/r)
                right = min(hi, (j+b+width)/r)
                assert left <= right
                new.append((left, right))
        pieces = new
    return pieces


def limiting(pairs, word):
    return sum((b-a for a, b in intersections(pairs, word, Q(1, 8))), Q(0))


def controls(name, pairs, minima):
    length = len(pairs)
    if length == 2:
        opposite = Q(1, 36) if name == "first" else Q(1, 68)
        assert minima == {"00": 0, "11": 0, "01": opposite, "10": opposite}
    if length == 3:
        assert minima["000"] == minima["111"] == 0
        assert minima["010"] == minima["101"] == Q(1, 58)
        assert minima["001"] == minima["110"] == Q(25, 396)
        assert minima["011"] == minima["100"] == Q(13, 198)
    if length > 2 and length % 2:
        m = length//2
        # δ* (1−q^m)/(1+q^m) starts at zero. Substitute q=3−2√2
        # and multiply q^m by q to get the rational update below.
        bound = Q(0)
        for _ in range(m):
            bound = (bound+Q(1, 16))/(1+8*bound)
        isolated = "0"*(m+1)+("10"*m)[:m]
        assert minima[isolated] >= bound


def patterns(score, details):
    data = saved("patterns.csv", "list length last word minimum fraction", 512)
    previous = None
    flip = str.maketrans("01", "10")
    for name, pairs in shared():
        length = len(pairs)
        case = name, length, pairs[-1][0]
        minima, densities = {}, {}
        valid = True
        for word in words(length):
            key = (*case, word)
            row = data.pop(tuple(map(str, key)))
            width = Q(row[0])
            fraction = limiting(pairs, word)
            assert 0 < fraction <= Q(1, 4)
            # Feasible at this width, but with empty interior, certifies the minimum.
            ok = 0 <= width and 128*width**2 < 1
            if ok:
                pieces = intersections(pairs, word, width)
                ok = bool(pieces) and all(left == right for left, right in pieces)
            ok &= row == [str(width), str(fraction)]
            score.test(key, "circle fields", ok, True)
            valid &= ok
            minima[word], densities[word] = width, fraction
        if valid:
            for word, value in minima.items():
                opposite = word.translate(flip)
                assert value == minima[opposite]
                assert densities[word] == densities[opposite]
            controls(name, pairs, minima)
        highest = max(minima.values())
        leaders = [w for w in minima if minima[w] == highest]
        if length >= 3:
            old, agreed = previous
            if agreed and valid:
                assert old <= highest
            score.test(case, "strict increase", agreed and valid, highest > old)
            single = any(sum(x != y for x, y in zip(w, w[2:])) == 1 for w in leaders)
            score.test(case, "one interior disagreement", valid, single)
            score.test(case, "all-zero frequency", valid,
                       densities["0"*length] == max(densities.values()))
        if name == "chain":
            previous = highest, valid
        if details:
            print(*case, "largest minimum", highest, "first word", leaders[0],
                  "ties", len(leaders), "fraction range",
                  min(densities.values()), max(densities.values()))
    assert not data


def at_tick(n, t):
    if t == 0:
        return "0"
    # x=4t√(n²+1). Find its nearest integer k, then ask |4x−4k|<1.
    square = 16*t*t*(n*n+1)
    k = isqrt(square)
    assert 4*square != (2*k+1)**2
    if 4*square > (2*k+1)**2:
        k += 1
    assert k > 0
    lower, upper = (4*k-1)**2, (4*k+1)**2
    assert 16*square not in (lower, upper)
    if lower < 16*square < upper:
        return "1" if k % 2 else "0"
    return "-"


def tick_lists():
    for length in (6, 8):
        yield "range", [(n, None) for n in range(2, length+2)]
    for name, pairs in shared():
        if len(pairs) <= 5:
            yield name, pairs


def check_prefix(short, longer):
    width = len(next(iter(short)))
    extra = len(next(iter(longer)))-width
    assert extra in (1, 2)
    for word, (first, count) in short.items():
        children = [longer[word+suffix] for suffix in words(extra)]
        assert sum(n for _, n in children) <= count
        for tick, n in children:
            if n:
                assert count and tick >= first


def ticks(score, details):
    data = saved("ticks.csv", "list length last word first hits fraction", 384)
    lists = list(tick_lists())
    counts = sorted({n for _, pairs in lists for n, _ in pairs})
    tables = {n: "".join(at_tick(n, t) for t in range(131072)) for n in counts}
    previous = {}
    for name, pairs in lists:
        length = len(pairs)
        case = name, length, pairs[-1][0]
        observed = {w: ["", 0] for w in words(length)}
        for t in range(131072):
            word = "".join(tables[n][t] for n, _ in pairs)
            if "-" not in word:
                if observed[word][0] == "":
                    observed[word][0] = t
                observed[word][1] += 1
        assert observed["0"*length][0] == 0
        if name in previous:
            check_prefix(previous[name], observed)
        previous[name] = observed
        valid = True
        deviations = {}
        for word, (first, number) in observed.items():
            key = (*case, word)
            row = data.pop(tuple(map(str, key)))
            fraction = Q(1, 4**length) if name == "range" else limiting(pairs, word)
            ok = row == [str(first), str(number), str(fraction)]
            score.test(key, "tick fields", ok, True)
            valid &= ok
            expected = 131072*fraction
            deviations[word] = abs(number-expected)/expected
        total = sum(n > 0 for _, n in observed.values())
        if name != "range":
            score.test(case, "all hit", valid, total == 2**length)
            score.test(case, "within 25 percent", valid, max(deviations.values()) <= Q(1, 4))
        elif length == 6:
            score.test(case, "all short words", valid, total == 64)
        else:
            score.test(case, "some long word missing", valid, total < 256)
            for word in ("01010101", "10101010"):
                score.test((*case, word), "alternating", valid, observed[word][1] > 0)
        if details:
            latest = max((first, word) for word, (first, n) in observed.items() if n)
            print(*case, "words hit", total, "latest first hit", latest,
                  "largest relative deviation", f"{float(max(deviations.values())):.6f}")
    assert not data


def check(details):
    score = Score()
    patterns(score, details)
    ticks(score, details)
    assert score.hits+len(score.missed)+len(score.open) == 928
    print("345 checked 512 shared-circle patterns and 384 words over 131,072 ticks.")
    print("Hits", score.hits)
    print("Misses", len(score.missed), score.missed)
    print("Unresolved", len(score.open), score.open)
    if score.open:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
