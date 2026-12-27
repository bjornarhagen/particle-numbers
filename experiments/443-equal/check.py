"""Check the two midpoint estimates. Use --details to audit all 352 steps."""
import argparse
import hashlib
import importlib.util
from fractions import Fraction as Q
from math import lcm
from pathlib import Path


DIR = Path(__file__).resolve().parent
SHA = "5e100c9c5d05c1e6203a8e5d657c8fa3f76dbc1d20a2b794c1b84c1282fd5fe4"
S = 5 << 96
SCALE = 10**18
Z = 1 << 48
U = Q(1, 1 << 96)
PERIOD = lcm(*range(1, 19))
N = 352
SITES = tuple(range(-192, 193))
CUTS = tuple(range(160, N+1, 32))
STEPS = tuple(range(1, N+1))
GROWTH, DELTA, LOG = Q(46645413, 10**8), Q(17206649, 10**14), Q(277258872, 10**8)
MISSES = []


def module(name, folder, file):
    source = DIR/(name+".py")
    if not source.is_file():
        source = DIR.parent/folder/file
    spec = importlib.util.spec_from_file_location(name, source)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def read(path, names, keys):
    text = path.read_text(encoding="ascii").splitlines()
    assert text[0] == names.replace(" ", ",") and len(text) == len(keys)+1
    out = {}
    for key, record in zip(keys, text[1:]):
        values = tuple(map(int, record.split(",")))
        assert len(values) == len(names.split()) and values[:len(key)] == key
        assert record == ",".join(map(str, values))
        out[key] = values[len(key):]
    return out


def load_tables():
    source = DIR/"handoff.csv"
    if not source.is_file():
        source = DIR.parent/"440-midpoint"/source.name
    assert hashlib.sha256(source.read_bytes()).hexdigest() == SHA
    initial = read(source, "case m field step_velocity", [(0, k) for k in SITES])
    assert all(abs(x) <= 2*S for pair in initial.values() for x in pair)
    history = read(DIR/"steps.csv", "n b v e0 e1 e2 j d2 peak cap complete96 finite96 "
                   "k96 fit24 transfer24 slack24", [(n,) for n in STEPS])
    ends = read(DIR/"endpoint.csv", "n k field velocity", [(n, k) for n in CUTS for k in SITES])
    cases = [(n, case, m) for n in CUTS for case in (0, 1) for m in (1, 2)]
    tests = read(DIR/"margins.csv", "n case m valid y96 d0 dm proj length p h start low high "
                 "ref upper winding projection polygon", cases)
    assert (len(history), len(ends), len(tests)) == (352, 2695, 28)
    return [initial[0, m] for m in SITES], history, ends, tests


def constants():
    lo, hi = Q(46645, 100000), Q(46646, 100000)
    assert lo < GROWTH-Q(1, 10**8) < GROWTH+Q(1, 10**8) < hi
    floor_rate = 2*lo-hi
    assert floor_rate == Q(46644, 100000)
    log = Q(0)
    for j in range(47, 0, -2):
        log = Q(8, j)+log/9
    log /= 3
    assert LOG-Q(1, 10**8) < log and log+Q(9, 49*3**49) < LOG+Q(1, 10**8)
    assert LOG+Q(1, 10**8) < min(4*Q(699, 1000), Q(595, 100)*lo)
    assert 594*hi < 100*log and 114*floor_rate > 76*Q(699, 1000)
    assert lo*120 > 79*Q(7, 10) and 140 < 9*16
    assert Q(17, 100)**2*(41**2*4+28**2*64+81) < 42**2
    assert Q("9e-22")+55*Q("1.3e-20") < Q(1, 1000)
    assert 6*Q(".172")+3*Q(".172")**2 < Q("1.13") < Q("1.6")*(lo+Q(1, 4))
    assert 24*floor_rate > 11
    extra = Q((297 << 4)+24*(43+(1 << 8)), 1 << 76)
    assert extra < Q(2, 10**19)
    assert (55*13+64 == 779) and extra+Q(779, 10**21) < Q(1, 10**18)
    c = Q(173, 10**9)
    b = Q(11, 10**7)
    assert Q(172, 10**9) < DELTA-Q(1, 10**14) < DELTA+Q(1, 10**14) < c
    assert 6*c < b and 7*hi < 5*log/4 and 7*Q(48, 100) < 5*log/4
    assert 7*hi < 1+log and LOG < 3
    e = Q(48, 100)*b*b+c*b+Q(2, 10**14)+c*Q(8, 10**8)+14*c*Q(1, 10**8)
    assert e < Q(9, 10**13)
    assert 7*GROWTH < Q(7, 2) and GROWTH/8 < Q(3, 50)
    for x, end in ((Q(7, 2), 36), (Q(3, 50), 17)):
        tail = Q(2)
        for i in range(1, end+1):
            tail *= x/i
        assert 2*x < end+1 and tail < Q(1, 10**15)
    for point, sign in ((Q(15, 4), 1), (Q(4), -1)):
        assert sign*DELTA*(LOG-1-GROWTH*point)/32 > Q(101, 10**12)
    value = Q(1)
    for i in reversed(range(1, 7)):
        value = 1+value*Q(27, 10*i)
    assert value > 14 and 59*lo > 27
    assert 2*b+Q(13, 10**10) < Q(19, 100)
    for factor in (Q(194, 100), 14*Q(4, 100), 14*Q(5, 100)):
        assert Q(9, 10)*factor*Q(172, 10**9)/32 > Q(13, 10**10)
    m = Q(9, 8)
    assert (1+48*m) < 48*m*m
    assert 3*Q(65, 32)**2-Q(17, 16) < 12
    assert ((4*m+1)**2+16*m*m+200) < 9*32*m*m


def mark(label, passed):
    if not passed:
        MISSES.append(label)


def check_up(value, y, scale):
    assert value-1 < y*scale <= value


def propagation(history):
    y = [Q(779, 10**21), Q(1, 10**18)]
    k = Q(1, 10**17)
    y = [-((-a)//U)*U for a in y]
    k = -((-k)//U)*U
    valid = [True, True]
    endpoints = {}
    for n in STEPS:
        row = history[n,]
        b, v, e0, e1, e2, j, d2, peak, cap, c, finite, char, fit, cost, slack = row
        assert min(row[:-1]) >= 0
        assert d2 <= 384**2*b and peak <= (Z+1)*b
        target = min(b*Z, peak+2**35*d2)
        r = cap-v
        assert r >= 0 and Z*r*r >= target
        assert not r or Z*(r-1)**2 < target
        lip = Q(149, 64)
        amp = min(Q(cap, S), 2)+Q(1, 32)
        x = (4*max(lip, 3*amp*amp-lip)/9-Q(1, 4))/8
        assert 0 < x < 1
        factor = (6+4*x+x*x)/(6-2*x)
        residual = Q(18*j+PERIOD*(e1+64*e2), 18*PERIOD*64*S**3)
        for case, value in enumerate((c, finite)):
            check_up(value, factor*(y[case]+residual), 1/U)
            y[case] = value*U
            if valid[case] and (cap > 2*S or y[case] >= Q(1, 32)):
                valid[case] = False
                mark(("invalid", n, case), False)
            if n in CUTS:
                endpoints[n, case] = (int(valid[case]), value)
        if n <= 56:
            uniform = Q(e0+e1+64*e2, 64*S**3)
            check_up(char, k+Q(3, 2)*y[0]+uniform/8, 1/U)
            k = char*U
            check_up(cost, k+y[0]/4, 10**24)
            assert slack+cost+fit == 99*10**12
            mark(("early", n), valid[0] and slack > 0)
        else:
            assert char == fit == cost == slack == 0
    for i in range(2):
        mark(("final error", i), valid[i] and y[i] < Q(1, 100))
    return endpoints


def floor_root(entry, square, offset):
    left, right = Q(entry, SCALE)+offset, Q(entry+1, SCALE)+offset
    assert (left <= 0 or left*left <= square) and right > 0 and right*right > square


def ceiling_root(entry, square, add):
    left, right = Q(entry-1, SCALE)-add, Q(entry, SCALE)-add
    assert (left < 0 or left*left < square) and right >= 0 and right*right >= square


def projections(old, bounds, ends, tests):
    accepted = [[], []]
    for n in CUTS:
        field = {m: ends[n, m][0] for m in SITES}
        velocity = {m: ends[n, m][1] for m in SITES}
        energy = old.energy(field, velocity)
        area = {m: old.inspect_curve(field, m) for m in (1, 2)}
        assert area[1][1] == area[2][1]
        d = [sum(Q(abs((k-i)*v), S) for k, v in field.items()) for i in range(3)]
        first = Q(sum(field.values()), S)
        second = Q(sum((-v if m % 2 else v) for m, v in field.items()), S)
        for i in range(2):
            valid, ticks = bounds[n, i]
            y = ticks*U
            for m in (1, 2):
                test = tests[n, i, m]
                assert test[:2] == (valid, ticks)
                d0, dm, proj, length, p, h, start, low, high, ref, upper, winding, turn, poly = test[2:]
                dot, squared, angle = area[m]
                for entry, value in ((d0, d[0]), (dm, d[m]), (ref, energy), (high, second+y)):
                    check_up(entry, value, SCALE)
                for entry, value in ((proj, dot), (p, dot-d[m]/256-y),
                                     (start, first-y), (low, second-y)):
                    assert entry <= SCALE*value < entry+1
                ceiling_root(upper, 36*y*y*energy, energy+9*y*y)
                floor_root(length, squared, 0)
                floor_root(h, squared, d[0]/128+y)
                assert winding == (angle if valid and h > 0 else 99)
                limit, neck = ((104, 10) if m == 1 else (185, 29))
                good = bool(valid and upper < limit*10**16)
                assert turn == int(good and p > neck*10**16)
                assert poly == int(good and h > neck*10**16 and start > 0 and angle == m)
                if turn or poly:
                    accepted[i].append((n, m))
                if m == 1:
                    if n == 160:
                        mark(("second positive", i), valid and low > 0)
                    if n == N:
                        mark(("second negative", i), valid and high < 0)
                        mark(("projection", i), turn)
                        mark(("polygon", i), poly)
            if DETAILS:
                print("443 cut", n, "case", i, "valid", valid, "Y96", ticks,
                      "second18", low, high, "energy18", upper, "winding", winding)
    assert len({m for results in accepted for _, m in results}) <= 1
    for i, results in enumerate(accepted):
        print("443 case", i, "first step and permanent count", results[0] if results else "open")


def rotation_rows():
    # Real numerator for powers of (a+ib)/d via the Chebyshev recurrence.
    table = []
    for j in range(64):
        x, y, den = 4096-j*j, 128*j, 4096+j*j
        assert x*x+y*y == den*den
        for a in (x, -y, -x, y):
            prev, curr, p = 1, a, den
            line = []
            for _ in range(384):
                line.append((Z*curr)//p)
                prev, curr, p = curr, 2*a*curr-den*den*prev, p*den
            table.append(line)
    return table


def density_check(record, density, table):
    center = density[384]
    left, right = density[:384][::-1], density[385:]
    assert left == right
    a = [u+v for u, v in zip(left, right)]
    assert record[7] == sum(m*m*abs(x) for m, x in enumerate(a, 1))
    excess = sum(x for x in a if x > 0)
    values = (sum(v*w for v, w in zip(a, row)) for row in table)
    assert record[8] == center*Z+excess+max(values)


def fit_check(n, stored, w):
    # Horner for T_35 on the step start and T_16 on the variable.
    left = GROWTH*(n-1)/8
    constant = Q(1)
    for i in range(35, 0, -1):
        constant = 1+left*constant/i
    terms = [Q(1)]
    for i in range(16, 0, -1):
        terms = [Q(1)]+[x*GROWTH/(8*i) for x in terms]
    coeff = [Q(0)]*18
    for i, x in enumerate(terms):
        coeff[i] += x*(LOG-1-left)
        coeff[i+1] -= x*GROWTH/8
    loss = Q(0)
    for i, row in enumerate(w[1:]):
        actual = Q(8*(i+1)*(sum(row[::2])-sum(row[1::2])), S)
        loss += abs(actual-coeff[i]*DELTA*constant/32)
    check_up(stored, loss, 10**24)


def full(initial, history, ends):
    old = module("check395", "395-oneleft", "check.py")
    prop = module("series", "395-oneleft", "series.py")
    old.check_short()
    prop.check_packing()
    table = rotation_rows()
    start = initial
    for n in STEPS:
        x, v = zip(*start)
        w, cube, density = prop.propose(list(x), list(v))
        assert list(zip(w[0], w[1])) == start
        record = (n, *history[n,])
        old.check_series(record, w, cube, density)
        density_check(record, density, table)
        if n <= 56:
            fit_check(n, record[13], w)
        start = []
        for values in zip(*w):
            a, b = values[-1], 0
            for x in values[-2::-1]:
                a, b = a+x, b+a
            start.append((a, b))
        if n in CUTS:
            assert [(a, 8*b) for a, b in start] == [ends[n, m] for m in SITES]
        del w, cube, density
        if n % 32 == 0:
            print("443 full replay step", n, flush=True)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    initial, history, ends, tests = load_tables()
    bounds = propagation(history)
    reference = module("check430", "430-bracket", "check.py")
    projections(reference, bounds, ends, tests)
    for label, pos, select in (("worst fit", -3, max), ("largest transfer", -2, max),
                               ("least slack", -1, min)):
        value, n = select((history[i,][pos], i) for i in range(1, 57))
        print("443", label, "in 1e-24", value, "at step", n)
    if DETAILS:
        full(initial, history, ends)
        print("443 full polynomial replay checked")
    else:
        print("443 endpoints and reported bounds checked. Use --details for all polynomials.")
    print("443 misses", MISSES)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    DETAILS = parser.parse_args().details
    main()
