"""542. Protect a parity decision against changes after the camera selects a pair."""
import sys
from decimal import Decimal as D
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load():
    source = HERE.parent/"537-choice"/"choice.py"
    if not source.is_file():
        source = HERE/"source537.py"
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
p.HERE = HERE
PI, R, F, cut = p.PI, p.R, p.F, p.cut
pos = p.positive
DELTAS = ((-1, -1), (-1, 1), (1, -1), (1, 1))


def constants():
    c.margins()
    assert D(".92") < 1-2*D(".03")
    assert 2*D(".64") > 1+2*D(".03")
    k = D(4*10**6)
    e = D(".377")/k
    loss = D("7.56")*(1+e)**2/k.sqrt()+D(".508")*(1+e)*D(".12")
    assert 630*loss/(PI*D("26.6")**2) < D(".02") < D(".03")
    assert D(".45")+D("2.125")*R**2/D(10**7).sqrt() < D(".5")
    assert 1134903170**3 < 10**32


def read(b, far):
    # The permitted start window applies only to pre-delivery heights.
    x, gap = c.coordinate(b), 2*(b/far).ln()
    j = c.label(b, far) % 2
    choices = []
    while True:
        speed = PI*p.wait(j)/gap
        z = speed.sqrt()
        if pos(p.edge(j)-2-z):
            break
        if pos(p.edge(j+1)+2-z):
            choices.append((j, speed))
        j += 2
    (j, speed), = choices
    left = max(10**7, -cut(1-R*speed))
    right = cut(1+R*speed)
    valid = []
    for n in range(left, right+1):
        phase = x*speed/PI+D(n % 2)/2
        distance = PI*abs(phase-cut(phase+D(".5")))
        if pos(PI/4+D(".236")-distance-D("1.18")*abs(speed-n/R)):
            valid.append(n)
    n, = valid
    return j, n, cut(D(n)/2+n*x/(PI*R)+D(".5"))


def measure(n, h, case, bias, override=None, edge=False):
    def peak(i, sign):
        return p.sample(case, n, h+i, sign*bias)
    starts = [peak(i, (-1)**i) for i in range(3)]
    if override is not None:
        assert pos(D(".1")/(n*D(n).sqrt())-abs(override-starts[0]))
        starts[0] = override
    x = c.coordinate(starts[0])
    if edge:
        assert abs(x+D(".12")) < p.GUARD
    else:
        assert pos(x+D(".12"))
    assert pos(D(".019998")-x)
    j = p.choose(*starts[:2])
    m = p.wait(j)
    pairs = [(b, peak(m+i, -(-1)**i)) for i, b in enumerate(starts)]
    values = [c.argument(*pair) for pair in pairs]
    labels = [c.label(*pair) for pair in pairs]
    assert all(pos(y-x-D(".64")) and pos(D(".92")-y+x)
               for x, y in zip(values, values[1:]))
    hits = [i for i, v in enumerate(labels) if (v-j) % 2 == 0]
    choice = next(i for i in hits if pos(values[i]-labels[i]-D(".03"))
                  and pos(labels[i]+D(".97")-values[i]))
    return j, m, pairs, hits[0], choice


def deliver(n, pair, mode, guarded=True):
    half = D(".5")/(n*D(n).sqrt())
    if mode == 0:
        units = [cut(y*10**16+D(".5")) for y in pair]
        after = [D(z)/10**16 for z in units]
        display = [z*10**14 for z in units]
        assert all(pos(half-abs(x-y)) for x, y in zip(pair, after))
    else:
        after = [y+s*half for y, s in zip(pair, DELTAS[mode-1])]
        display = p.show(*after)
    change = abs(c.argument(*pair)-c.argument(*after))
    assert pos(D(".02")-change)
    before, final = c.label(*pair), c.label(*after)
    if guarded:
        assert before == final
    return mode, before, final, *display, *read(*after)


def examples():
    for n in (10**7, 10**7+1, 12656250, 102334155, 1134903170):
        for case in range(5):
            for a in (-119, -60, 0, 19):
                h = cut(D(n)/2+n*a/(R*PI*1000)+D(".5")) if a else n//2
                for sign in (-1, 1):
                    bias = sign*D(".45")/(n*D(n).sqrt())
                    j, m, pairs, old, i = measure(n, h, case, bias)
                    for mode in range(5):
                        data = deliver(n, pairs[i], mode)
                        yield n, case, a, sign, h, j, m, old, i, *data


def window_edge():
    # Every solution of |l-t n|<.1/sqrt(n) lies at the nearest even n to l/t.
    t = D(".12")/(PI*R)
    assert pos(t-D(".1")/D(10**7).sqrt())
    for l in range(cut(t*10**7), cut(t*11*10**6)+2):
        n = 2*cut(l/(2*t)+D(".5"))
        if n < 10**7 or n > 11*10**6:
            continue
        if not pos(D(".1")/D(n).sqrt()-abs(l-t*n)):
            continue
        h = n//2-l
        b = F*D(".06").exp()
        data = measure(n, h, 0, D(0), b, edge=True)
        j, m, pairs, old, i = data
        assert j == 0 and m == 61500
        A = c.argument(*pairs[0])
        if cut(A) % 2 == 0 and pos(abs(A-cut(A+D(".5")))-D(".10")):
            assert i == old == 0
            after = b+D(".5")/(n*D(n).sqrt())
            assert pos(-D(".12")-c.coordinate(after))
            return n, h, j, m, 1, i, *deliver(n, pairs[i], 3)
    raise AssertionError("open edge control")


def controls():
    common = None
    for k, n in enumerate((11808000, 13248000)):
        h = n//2
        j, m, pairs, old, i = measure(n, h, 0, D(0), F+k*D("1e-18"))
        assert j == k and n == 192*m and old == 0 and i == k+1
        for rule, idx in enumerate((old, i)):
            data = deliver(n, pairs[idx], 0, guarded=bool(rule))
            if not rule:
                if common is not None:
                    assert common == data[2:]
                common = data[2:]
                assert data[-3:] == (1, 13248000, 6624000)
            yield n, h, j, m, rule, idx, *data
    yield window_edge()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    constants()
    tests, extra = list(examples()), list(controls())
    p.write("tests.csv", "n case a sign h j m old i mode L after b far decoded_j count index", tests)
    p.write("controls.csv", "n h j m rule i mode L after b far decoded_j count index", extra)
    changed = sum(row[7] != row[8] for row in tests[::5])
    totals = [sum(row[8] == i for row in tests[::5]) for i in range(3)]
    misses = [r[:4] for r in tests if r[-3:] != (r[5], r[0], r[4]+r[8])]
    misses += [r[:2] for r in extra if r[4] and r[-3:] != (r[2], r[0], r[1]+r[5])]
    print("542 changed", changed, "selection totals", totals, "misses", misses)
