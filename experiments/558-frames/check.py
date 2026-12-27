"""558. Reconstruct gate indices and interpolation without streaming the trace."""

import argparse
import csv
import sys
from fractions import Fraction as Q
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from math import ceil, comb, factorial, floor, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
B = 1 << 56
R = Q(5, 2)
STEP = 1 << 18
G = 1 << 315
PI = 4*sum(Q((-1)**i, (2*i+1)*v**(2*i+1)) for v in (2, 3) for i in range(195))
PI = Q(floor(G*PI), G)


def load():
    path = ROOT.parent/"554-precision"/"check.py"
    if not path.is_file():
        path = ROOT/"replay554.py"
    spec = spec_from_file_location("check554", path)
    assert spec is not None and spec.loader is not None
    module = module_from_spec(spec)
    old = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = old
    return module


def power(x, sine=False):
    assert abs(x) < 4
    a = floor(x*G)
    if sine:
        term = result = a
        for j in range(3, 162, 2):
            term = -term*a*a//(G*G*j*(j-1))
            result += term
    else:
        term = result = G
        for j in range(1, 162):
            term = term*a//(j*G)
            result += term
    return Q(result, G)


def near(x):
    return floor(x+Q(1, 2))


def margins():
    assert 4**162*G < factorial(162)
    assert Q("3.14159") < PI < Q("3.14160")
    k = 4000000
    # Upper bound on epsilon^{-1}.
    lim = 48000000*7000
    assert Q(4)*R**2/3162 < Q(".008")
    assert Q(lim, 2*B) < Q(".000003")
    assert (Q(".5")/k+Q(".501")*Q("2.000001")) < Q("1.01")
    assert Q(".51")*Q("2.000001")**2 < 3
    assert Q(".5")+(Q("1.75")+Q(".75")+Q(22, k))/k < Q(".501")
    assert power(Q(".25"))*(1+sum(Q(1, j) for j in range(1, 11))) < Q("5.1")
    assert (Q("2.000001")*PI/16)**22*lim/comb(22, 11) < Q(".001")
    assert 3*(PI/(16*STEP))**2*lim/8 < Q(".071")
    assert Q("5.1")*Q(".119")+Q(".001")+Q(".071")+Q(".008") < Q(".69")
    assert Q(".69")+Q(26, 3162) < Q(".90")
    assert Q(".105")*(1-(PI/16)**2)-Q(2, k) > Q(".10")
    assert (PI/16)**2+Q(2, k) < Q(".04")
    assert power(Q("-2.25")) > Q(".105")
    assert Q(".105")*Q(1, 40)**2 > Q(6, k)
    assert Q(".501")+Q(663300+8, 10000000) < Q(".572")
    assert Q(".501")+Q(1989900+8, 41900000) < Q(".572")
    assert Q(".572")*PI*R < Q("4.5")
    # Post-plan baseline resolving ambiguity with a quarter-lap sample.
    assert Q(".80")+Q(".31") < 2*(Q(".572")-Q(1, 160000000))
    assert Q(".105")*power(Q(".23")*PI, True)**2-Q(2, k) > Q(".04")
    assert Q(".107")*power(Q(".19")*PI, True)**2+Q(2, k) < Q(".04")


class Local:
    def __init__(self, N, n, phase, sign):
        self.M = 16*N
        self.n = n
        self.k = n/R
        self.origin = Q(phase, 8)
        self.inv = Q(n*isqrt(n*G**2), G)
        self.timing = sign/(100*self.inv)

    @lru_cache(maxsize=256)
    def frame(self, j):
        x = (j+self.origin)/self.M
        cycles = self.n*x
        periods = floor(cycles)
        jitter = (-1)**j*self.timing
        t = PI*R*x+jitter/self.k
        z = PI*(cycles-periods-Q(1, 2))+jitter
        a = power(-t/2)
        c = -Q(7, 4)+17*t/32+3*a/4
        s = power(z, True)
        w = a*(s*s-c*power(2*z, True)/self.k)
        measured = w+(-1)**(periods+1)*8*self.timing*s
        code = measured*B
        assert near(code-Q(1, 10**50)) == near(code+Q(1, 10**50))
        return near(code)

    def low(self, i):
        # Search each required trough independently from its preceding center.
        first = ceil(Q((i-1)*self.M, self.n)-self.origin)
        assert 10*self.frame(first) > B
        for j in range(first+1, first+13):
            if self.frame(j)*25 <= B:
                assert self.frame(j-1)*25 > B
                return j
        raise AssertionError(("no low", i))

    def start(self, trigger):
        previous = floor(self.n*(trigger+self.origin)/self.M)
        return previous+(1 if self.low(previous+1) >= trigger else 2)

    def gates(self, frames):
        full = floor(self.n*(frames-1+self.origin)/self.M)
        return full+int(self.low(full+1) < frames)

    def peak(self, i):
        first = self.low(i)
        stop = self.low(i+1)
        ready = self.low(i+2)
        j = max(range(first, stop), key=self.frame)
        assert j+11 <= ready
        vals = [self.frame(p) for p in range(j-11, j+12)]
        peak = max(fit(vals[:22]), fit(vals[1:]))
        center = power(-PI*R*i/(2*self.n))
        return Q(self.frame(j), B), peak, center


def fit(values):
    # Newton differences in the monomial basis, scaled by 21!.
    row = values
    poly = [0]*22
    basis = [1]
    for d in range(22):
        value = row[0]*(factorial(21)//factorial(d))
        for i, b in enumerate(basis):
            poly[i] += value*b
        basis = [a+(10-d)*b for a, b in zip([0]+basis, basis+[0])]
        row = [v-u for u, v in zip(row, row[1:])]
    # All Bernstein coefficients of the second derivative must be negative.
    second = [i*(i-1)*poly[i] for i in range(2, 22)]
    for i in range(20):
        coefficient = sum(Q(comb(i, k)*second[k], comb(19, k)) for k in range(i+1))
        assert coefficient < 0
    def score(k, diff):
        t = Q(k, STEP)
        if diff:
            return sum(i*poly[i]*t**(i-1) for i in range(1, 22))
        return sum(v*t**i for i, v in enumerate(poly))
    # Find consecutive mesh points bracketing the derivative root, or an edge.
    left, right = 0, STEP
    while right-left > 1:
        mid = (left+right)//2
        if score(mid, True) >= 0:
            left = mid
        else:
            right = mid
    return max(score(k, False) for k in (left, right))/(B*factorial(21))


def trial(lib, N, n, phase, a, sign):
    M = 16*N
    trigger = ceil(Q((500+a)*M, 1000))
    frames = ceil(Q(572*M, 1000))
    src = Local(N, n, phase, sign)
    H, gates = src.start(trigger), src.gates(frames)
    proc = lib.Processor(N)
    # Post-plan baseline. Fit the count from the gate total and a parity sample.
    odd = int(100*src.frame(M//2) < 7*B)
    estimate = M*gates//(frames-1)
    possible = [w for w in range(estimate-3, estimate+4)
                if Q("-.31") < gates-Q((frames-1)*w, M) < Q(".8") and w % 2 == odd]
    assert possible == [n]
    rough, errors = [], []
    def measure(offset):
        raw, fit, reference = src.peak(H+offset)
        rough.append((near(raw*proc.B), src.inv*abs(raw-reference)))
        errors.append(src.inv*abs(fit-reference))
        return near(fit*proc.B)
    start = measure(0), measure(1)
    h = proc.label(*start)
    assert h == int(N == 48000000)
    m = 663300*3**h
    length = 656667*3**h
    branch, i = proc.commit(h, start[0], measure(length))
    assert length+2 < m and H+m+i+2 <= gates
    b, far = start[i], measure(m+i)
    result = proc.read(b, far)
    assert result == (h, n, H+i)
    assert max(errors)+Q(26, 3162) < 1 and max(errors) < Q(".9")
    error = max(errors)*10**6
    assert ceil(error-Q(1, 10**40)) == ceil(error+Q(1, 10**40))
    raw0, raw1 = (q[0] for q in rough[:2])
    naive = proc.label(raw0, raw1) if proc.value(raw1) > proc.value(raw0) else -1
    bad = sum(x > Q("1.01") for _, x in rough)
    assert bad >= 1 and power(Q("-2.245"))-2/src.k > Q(".10")
    assert 2/src.k < Q(".04")
    return ((N, n, phase, a, sign, frames, gates, H, h, m, length, branch, i,
             b, far, *result, ceil(error)), (N, n, bad, naive, 0, 0))


def verify(name, columns, expected, verbose):
    with (ROOT/name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == columns.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == len(expected) == 4
    for actual, label in zip(rows, expected):
        assert actual == label, (actual, label)
        if verbose:
            print(name, *label)
    print("558 verified", name, "four rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    lib = load()
    inputs = zip([12000000]*3+[48000000], [10000003, 10101024, 11876543, 42631246],
                 [1, 3, 5, 7], [-7, 0, 1, -2], [-1, 1, -1, 1])
    cases, controls = zip(*(trial(lib, *row) for row in inputs))
    columns = "N n phase a sign frames gates H j m L branch i b far decoded count index error"
    verify("tests.csv", columns, cases, args.details)
    verify("controls.csv", "N n raw_bad raw_label aligned_low offset_high", controls, args.details)
