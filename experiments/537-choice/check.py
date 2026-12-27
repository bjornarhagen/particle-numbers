"""537. Check all six physical peak enclosures and decode the chosen pair."""
import argparse
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def load():
    path = HERE/"replay531.py"
    if not path.exists():
        path = HERE.parent/"531-pilot"/"check.py"
    spec = spec_from_file_location("replay531", path)
    module = module_from_spec(spec)
    saved = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = saved
    return module


p = load()
PI, R, F = p.PI, p.R, p.F


def bounds():
    p.margins()
    assert Q(139998, 10**6) > Q("3.15")*(Q(".044")+Q(1, p.K))
    assert Q("3.15")*2 < Q(2*p.K, 10**6)
    b = Q(".377")/p.K
    # For s_i/k the distance to 1 is at most b. For their difference
    # before dividing by k use twice the .127 frequency error.
    error = Q(".12")*Q(".254")*(2+2*b)
    assert Q(".64")*PI*Q("30.8")**2 < 630*(Q("3.13")*(1-2*b)-error)
    assert Q(".92")*PI*Q("26.6")**2 > 630*(Q("3.15")*(1+b)**2+error)
    assert Q(".64")*R*61500 < 630*190 and Q(".92")*R*60000 > 630*192
    assert 2*Q(".64") > 1 and 2*Q(".92") < 2


def x(height):
    return -2*p.log(height/F)


def code(start, finish):
    u = x(start)
    difference = x(finish)-u
    assert p.safe(difference-Q("1e-5"))
    value = 630*(PI/difference)**2*u/PI
    if start == F:
        assert value == 0
        return value, 0
    return value, p.cut(value)


def choose(pairs, j):
    args, floors = zip(*(code(*pair) for pair in pairs))
    assert all(p.safe(v-u-Q(".64")) and p.safe(Q(".92")-v+u)
               for u, v in zip(args, args[1:]))
    assert p.safe(Q(".019998")-x(pairs[0][0]))
    for start, _ in pairs:
        assert p.safe(Q(".02")-x(start)) and p.safe(x(start)+Q(".12"))
    hits = [i for i, v in enumerate(floors) if (j-v) % 2 == 0]
    return floors, min(hits)


def trial(n, h, case, bias, expected=None):
    def measured(offset, sign):
        envelope = p.peak(n, h+offset, case)
        answer = envelope[0]+sign*bias
        p.feasible(envelope, answer, p.budget(n))
        return answer
    starts = [measured(i, sign) for i, sign in enumerate((1, -1, 1))]
    j = p.pilot(*starts[:2])
    m = p.wait(j)
    pairs = list(zip(starts, (measured(i+m, sign) for i, sign in enumerate((-1, 1, -1)))))
    numbers, i = choose(pairs, j)
    b, far = pairs[i]
    bit = code(b, far)[1] % 2
    if expected is None:
        ans = p.decode(n, h+i, b, far, bit)
    else:
        assert j == expected
        for l, pair in enumerate(pairs):
            assert abs(x(pair[0])-PI*R*l/n) < p.TOL
            assert abs(x(pair[1])-x(pair[0])-PI*R*m/n) < p.TOL
            assert numbers[l] == (630*l*n/R)//(m*m)
        ans = exact_case(b, far, bit)
    return h, j, m, *numbers, i, *p.show(b, far), *ans


def exact_case(b, far, bit):
    # Independent bin search. R*s is exactly integral on the pure
    # controls by their gap formula. Use that identity to handle ties.
    matches = []
    gap = x(far)-x(b)
    j = bit
    while True:
        u = 2000*Q(9, 8)**j
        mark = PI*p.wait(j)
        if p.safe(gap-mark/(u-2)**2):
            break
        if p.safe(gap-mark/(9*u/8+2)**2):
            matches.append(j)
        j += 2
    (j,) = matches
    count = p.cut(R*PI*p.wait(j)/gap+Q(1, 2))
    assert count >= 10**7 and abs(R*PI*p.wait(j)-count*gap) < p.TOL
    phase = Q(count, 2)+count*x(b)/(R*PI)
    rank = p.cut(phase+Q(1, 2))
    assert p.safe(PI/4+Q(".236")-PI*abs(phase-rank))
    return j, count, rank


def rows():
    for n in (10**7, 10**7+1, 12656250, 102334155, 1134903170):
        for case in range(5):
            for a in (-119, -60, 0, 19):
                h = n//2 if a == 0 else p.cut(Q(n+1, 2)+n*Q(a, 1000)/(R*PI))
                for sign in (-1, 1):
                    yield n, case, a, sign, *trial(n, h, case, sign*9*p.budget(n)/10)


def controls():
    for j in (0, 1, 2, 3, 10, 11, 20, 21, 40, 41):
        n = p.wait(j)*2*((96*Q(9, 8)**j)//1)
        yield n, *trial(n, n//2, 0, Q(0), j)


def verify(filename, header, rows, size):
    with (HERE/filename).open(newline="") as f:
        table = csv.reader(f)
        assert next(table) == header.split()
        actual = [tuple(map(int, row)) for row in table]
    assert len(actual) == len(rows) == size
    for i, (got, expected) in enumerate(zip(actual, rows), 2):
        assert got == expected, (filename, i, got, expected)


def audit(details):
    bounds()
    tests, pure = list(rows()), list(controls())
    verify("tests.csv", "n case a sign h j m L0 L1 L2 i b far decoded_j count index", tests, 200)
    verify("controls.csv", "n h j m L0 L1 L2 i b far decoded_j count index", pure, 10)
    misses = []
    for row in tests+pure:
        count, h, j, m, *rest = (row[0], *row[-12:])
        l0, l1, l2, i, b, far, found, n, index = rest
        if (found, n, index) != (j, count, h+i):
            misses.append((count, h, j))
        if len(row) == 13 and (l0, l1, l2, i) != (0, 0, 1, 2*(j % 2)):
            misses.append(("pure", count))
    if len({r[10] for r in tests}) != 3:
        misses.append("start choices")
    values = [v for row in tests for v in row[7:10]]
    if not min(values) < 0 < max(values):
        misses.append("floor signs")
    if details:
        print("537 label limits", min(values), max(values))
        print("537 odd-bin pure controls using third start", sum(r[7] == 2 for r in pure))
    print("537 checked", len(tests), "trials,", len(pure), "controls")
    print("537 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
