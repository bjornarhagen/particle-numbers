"""Check histogram identities, sharp prediction errors and 119 trajectory records."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as Q
import importlib.util
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"119-launch"/"check.py"
if not SOURCE.is_file():
    SOURCE = HERE/"check119.py"
spec = importlib.util.spec_from_file_location("check119", SOURCE)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)
MASKS = dict(A=1+2+8+512+4096+4194304,
             B=1+2+8+8192+524288+4194304,
             C=1+4+16+512+4096+262144,
             D=1+4+16+512+262144+2097152)
# These two settings affect only this checker process.
audit.MASKS = MASKS
audit.HERE = HERE


def data(name):
    with (HERE/(name+".csv")).open() as f:
        yield from csv.DictReader(f)


def oriented():
    rings = {}
    seen = set()
    for prefix in ("", "R"):
        for name, mask in MASKS.items():
            bits = f"{mask:027b}"
            if not prefix:
                bits = bits[::-1]
            assert len(bits) == 27 and bits.count("1") == 6
            for j in range(27):
                turn = bits[j:]+bits[:j]
                assert turn not in seen
                seen.add(turn)
            rings[prefix+name] = bits
    return rings


def full_rank(matrix):
    """Verify the saved columns by exact elimination through the rows."""
    k = 0
    a = [list(map(Q, r)) for r in matrix]
    for col in range(len(a[0])):
        j = next(i for i in range(k, len(a)) if a[i][col])
        a[j], a[k] = a[k], a[j]
        for i in range(k+1, len(a)):
            factor = a[i][col]/a[k][col]
            a[i] = [u-factor*v for u, v in zip(a[i], a[k])]
        k += 1
    return k


def geometry(width, rings):
    def histogram(bits):
        return Counter((bits+bits)[i:i+width] for i in range(27))
    vectors = [histogram(bits) for bits in rings.values()]
    a, b, c, d, ra, rb, rc, rd = vectors
    assert (a == b) == (c == d) == (width <= 8)
    assert (a+rc == b+rd) == (ra+c == rb+d) == (width <= 9)
    if width == 9:
        for left, right, u, v in ((a, b, 2, 3), (c, d, 5, 6)):
            for i in range(512):
                s = f"{i:09b}"
                marks = [j for j in range(1, 8) if s[j] == "1"]
                sign = 1 if s[0] == s[-1] else -1
                assert left[s]-right[s] == sign*(int(marks == [u])-int(marks == [v]))
    return vectors


def estimates(rows, vectors, columns, targets, width, mode):
    weights = list(map(Q, rows[0][mode+"_weights"].split()))
    assert len(weights) == len(columns)
    direct, linear = [], []
    for i, row in enumerate(rows):
        assert weights == list(map(Q, row[mode+"_weights"].split()))
        tied = [v for hist, v in zip(vectors, targets) if hist == vectors[i]]
        value = Q(row["any_"+mode])
        assert 2*value == min(tied)+max(tied)
        direct.append(abs(value-targets[i]))
        pred = Q(row["sum_"+mode])
        assert sum(vectors[i][w]*x for w, x in zip(columns, weights)) == pred
        linear.append(abs(pred-targets[i]))
    lower = max(abs(x-y) for g, x in zip(vectors, targets)
                for h, y in zip(vectors, targets) if g == h)/2
    assert max(direct) == lower
    if width == 9:
        # Four disjoint terms in each independent relation.
        a, b, c, d, ra, rb, rc, rd = targets
        lower = max(abs(a+rc-b-rd), abs(ra+c-rb-d))/4
    assert max(linear) == lower
    return max(direct), max(linear)


def matches(turns, detail):
    rings = oriented()
    lags = []
    for bits in rings.values():
        lags.append([sum(x == y == "1" for x, y in zip(bits, bits[i:]+bits[:i])) for i in range(27)])
    assert lags[0] == lags[1] == lags[4] == lags[5]
    assert lags[2] == lags[3] == lags[6] == lags[7]
    for k in range(1, 7):
        geometry(k, rings)
    tables = defaultdict(list)
    for row in data("matches"):
        tables[int(row["width"])].append(row)
    assert set(tables) == {7, 8, 9, 10}
    signed = [Q(v) for v in turns+[-w for w in turns]]
    for width, rows in sorted(tables.items()):
        vectors = geometry(width, rings)
        distinct = len({frozenset(hist.items()) for hist in vectors})
        upper = 6 if width == 9 else distinct
        columns = rows[0]["columns"].split()
        matrix = [[row[w] for w in columns] for row in vectors]
        assert full_rank(matrix) == len(columns) == upper
        assert (distinct, upper) == ((3, 3), (4, 4), (8, 6), (8, 8))[width-7]
        assert len(rows) == 8
        for j, (key, bits) in enumerate(rings.items()):
            row = rows[j]
            assert row["name"] == key and int(row["winding"]) == signed[j]
            assert list(map(int, row["marks"].split())) == [i for i, bit in enumerate(bits) if bit == "1"]
            assert list(map(int, row["lags"].split())) == lags[j]
            pairs = [item.split("=") for item in row["histogram"].split()]
            assert {w: int(n) for w, n in pairs} == vectors[j] and len(pairs) == len(vectors[j])
            assert int(row["distinct"]) == distinct and int(row["rank"]) == upper
            assert row["columns"].split() == columns
        errors = [estimates(rows, vectors, columns, vals, width, label)
                  for vals, label in ((signed, "signed"), (list(map(abs, signed)), "absolute"))]
        if detail:
            print("121 width", width, "distinct", distinct, "rank", upper,
                  "signed and absolute errors (arbitrary, linear)", errors)


def verify(replay, detail):
    curves = []
    summary, controls, envelopes, patches, layers = [
        audit.grouped(t) for t in ("trials", "controls", "envelope", "patches", "states")]
    for case in MASKS:
        job, = summary[case]
        bits = int(job["bits"])
        attempts = controls[case]
        assert list(map(lambda r: int(r["bits"]), attempts)) == [128, 1536, 2048, 2560][:len(attempts)]
        assert len(attempts) >= 2 and bits == int(attempts[-1]["bits"])
        for failure in attempts[:-1]:
            assert int(failure["safe_bits"]) < 80 and int(failure["tick"]) <= audit.END
            assert not failure["mirrored_winding"] and not failure["mirrored_ok"]
            if replay or int(failure["bits"]) == 128:
                audit.replay(case, failure)
        success = attempts[-1]
        audit.start(case, bits, success)
        records = envelopes[case]
        caps = [int(row["cap"]) for row in records]
        assert len(caps) == int(success["tick"]) == int(job["ticks"]) == audit.END
        assert max(caps) == int(job["peak_cap"])
        assert int(success["safe_bits"]) == int(job["safe_bits"]) >= 80
        assert audit.budget(bits, caps, records) == (audit.END, int(job["safe_bits"]))
        assert all(0 <= int(r["next_chord_units"]) < 2**32 for r in records)
        states = {}
        for row in layers[case]:
            assert row["side"] not in states
            states[row["side"]] = list(zip(map(int, row["real"].split()),
                                           map(int, row["imag"].split()), strict=True))
            assert len(states[row["side"]]) == audit.N
        audit.terminal(job, states, success)
        by_tick, w = audit.count_events(patches[case], job, False)
        curves.append(w)
        if detail:
            counts = tuple(int(job[k]) for k in ("positive", "negative", "last_tick"))
            previous = {"A": (93,94,1787), "B": (92,94,1787), "C": (95,94,1766), "D": (93,94,1766)}
            print("121", case, counts, "matches 103", counts == previous[case], "winding", w[-1])
        if replay:
            audit.replay(case, success, records, by_tick, states)
    turns = [curve[-1] for curve in curves]
    matches(turns, detail)
    gaps = [(a-b, c-d) for a, b, c, d in zip(*curves)]
    first = [next(((j, g[k]) for j, g in enumerate(gaps) if g[k]), None) for k in (0, 1)]
    diff = next(((j, x, y) for j, (x, y) in enumerate(gaps) if x != y), None)
    if detail:
        print("121 onset", first, "first disagreement", diff, "matches 103",
              first == [(1373, 1)]*2 and diff == (1591, 1, 2))
    assert turns == [-1, -2, 1, -1]
    print("121  Checked four terminal boxes and exact bounds on eight labels",
          "with independent full replay" if replay else "conditional on trajectory summaries")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    csv.field_size_limit(1_000_000)
    verify("--replay" in sys.argv, "--details" in sys.argv)
