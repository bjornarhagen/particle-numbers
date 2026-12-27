"""542. Verify every report against the oscillator brackets and decode on a binary grid."""
import argparse
import sys
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load():
    source = HERE.parent/"537-choice"/"check.py"
    if not source.is_file():
        source = HERE/"replay537.py"
    spec = spec_from_file_location("choice537", source)
    assert spec is not None and spec.loader is not None
    solver = module_from_spec(spec)
    previous = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(solver)
    finally:
        sys.dont_write_bytecode = previous
    return solver


c = load()
p = c.p
c.HERE = HERE
PI, R, F, cut = p.PI, p.R, p.F, p.cut
safe = p.safe


def margins():
    c.bounds()
    assert 2*Q(".03") < 1-Q(".92")
    assert 2*Q(".64")-1 > 2*Q(".03")
    b = 1+Q(".377")/p.K
    err = Q(".12")*Q(".254")*2*b+Q("7.56")*b*b/2000
    assert err*630 < Q(".02")*Q("26.6")**2*PI
    assert Q(".02") < Q(".03")
    assert 1134903170**3 < 10**32


def reader(first, final, bit):
    # The camera already tested its window before delivery.
    x = c.x(first)
    gap = c.x(final)-x
    assert safe(gap)
    matches = []
    j = bit
    while True:
        u = 2000*Q(9, 8)**j
        mark = PI*p.wait(j)
        if safe(gap-mark/(u-2)**2):
            break
        if safe(gap-mark/(9*u/8+2)**2):
            matches.append(j)
        j += 2
    j, = matches
    freq = PI*p.wait(j)/gap
    center = cut(freq*R+Q(".317"))
    hits = []
    for n in range(max(10**7, center-1), center+2):
        delta = abs(freq-n/R)
        phase = freq*x+Q(n, 2)*PI
        dist = abs(phase-PI*cut(phase/PI+Q(1, 2)))
        if safe(Q(".4")-delta) and safe(PI/4+Q(".236")-Q("1.18")*delta-dist):
            hits.append(n)
    n, = hits
    return j, n, cut(Q(n+1, 2)+n*x/(R*PI))


def camera(n, h, case=0, sign=0, initial=None, edge=False):
    half = p.budget(n)/2

    def observed(offset, direction):
        env = p.peak(n, h+offset, case)
        height = env[0]+sign*direction*9*half/10
        if offset == 0 and initial is not None:
            height = initial
        p.feasible(env, height, half)
        return height

    near = [observed(l, 1-2*(l % 2)) for l in range(3)]
    j = p.pilot(*near[:2])
    m = p.wait(j)
    pairs = [(b, observed(m+l, 2*(l % 2)-1)) for l, b in enumerate(near)]
    if edge:
        assert abs(c.x(near[0])+Q(".12")) < p.TOL
    else:
        assert safe(c.x(near[0])+Q(".12"))
    assert safe(Q(".019998")-c.x(near[0]))
    codes = [c.code(*pair) for pair in pairs]
    for (x, _), (y, _) in zip(codes, codes[1:]):
        assert safe(y-x-Q(".64")) and safe(Q(".92")-y+x)
    allowed = [i for i, (_, code) in enumerate(codes) if code % 2 == j % 2]
    guarded = [i for i in allowed if safe(Q(".47")-abs(codes[i][0]-codes[i][1]-Q(1, 2)))]
    return j, m, pairs, min(allowed), min(guarded)


def delivery(n, h, j, i, pair, mode, old=False, edge=False):
    half = p.budget(n)/2
    if mode:
        signs = [1 if (mode-1) & bit else -1 for bit in (2, 1)]
        sent = [a+s*half for a, s in zip(pair, signs)]
        printed = p.show(*sent)
    else:
        sent = [Q(cut(x*10**16+Q(1, 2)), 10**16) for x in pair]
        assert all(safe(half-abs(a-b)) for a, b in zip(pair, sent))
        printed = tuple(int(z*10**30) for z in sent)
    a, L = c.code(*pair)
    b, after = c.code(*sent)
    assert safe(Q(".02")-abs(a-b))
    if edge:
        assert safe(-Q(".12")-c.x(sent[0]))
    if old:
        assert after == -1
        expected = 1, 13248000, 6624000
    else:
        assert L == after
        expected = j, n, h+i
    decoded = reader(*sent, after % 2)
    assert decoded == expected
    return mode, L, after, *printed, *decoded


def trials():
    for n in (10**7, 10**7+1, 12656250, 102334155, 1134903170):
        for case in range(5):
            for a in (-119, -60, 0, 19):
                h = n//2 if a == 0 else cut(Q(n+1, 2)+n*Q(a, 1000)/(R*PI))
                for sign in (-1, 1):
                    j, m, pairs, old, i = camera(n, h, case, sign)
                    for mode in range(5):
                        info = delivery(n, h, j, i, pairs[i], mode)
                        yield n, case, a, sign, h, j, m, old, i, *info


def edge():
    # Walk through every even count. Reject large integer residuals
    # first, including a guard against the grid error of pi.
    denom = 125*p.grid(PI)
    for n in range(10**7, 11000001, 2):
        numer = 6*n*p.G
        ell = (numer+denom//2)//denom
        gap = abs(numer-ell*denom)
        diff = denom**2-100*n*gap**2
        assert abs(diff)*10**55 > denom**2
        if diff < 0:
            continue
        x = Q("-.12")
        gap = (61500-ell)*PI*R/n-x
        value = 630*PI*x/gap**2
        if cut(value) % 2 or not safe(abs(value-cut(value+Q(1, 2)))-Q(".10")):
            continue
        h = n//2-ell
        b = F*p.series(Q(".06"), "exp")
        j, m, pairs, _, i = camera(n, h, initial=b, edge=True)
        assert j == 0 and m == 61500 and i == 0
        return n, h, j, m, 1, i, *delivery(n, h, j, i, pairs[i], 3, edge=True)
    raise AssertionError("window search open")


def controls():
    alias = []
    for label in (0, 1):
        n = 192*p.wait(label)
        h = n//2
        j, m, pairs, old, guarded = camera(n, h, initial=F+Q(label, 10**18))
        assert j == label and old == 0 and guarded == 1+label
        for rule, i in enumerate((old, guarded)):
            info = delivery(n, h, j, i, pairs[i], 0, old=not rule)
            if not rule:
                alias.append(info[2:])
            yield n, h, j, m, rule, i, *info
    assert alias[0] == alias[1]
    yield edge()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    args = cli.parse_args()
    margins()
    tests, extra = list(trials()), list(controls())
    c.verify("tests.csv", "n case a sign h j m old i mode L after b far decoded_j count index",
             tests, 1000)
    c.verify("controls.csv", "n h j m rule i mode L after b far decoded_j count index",
             extra, 5)
    assert {row[8] for row in tests} == {0, 1, 2}
    assert any(row[7] != row[8] for row in tests)
    if args.details:
        print("changes", sum(r[7] != r[8] for r in tests[::5]))
        print("selections", [sum(r[8] == i for r in tests[::5]) for i in range(3)])
        for row in extra:
            print("controls.csv", *row)
    print("542 verified 1000 deliveries, one shared pair, two protected pairs, and a window edge")
