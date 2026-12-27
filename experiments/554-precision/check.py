"""554. Rational reconstruction, prescribed quantizer ties and cost bounds."""

import argparse
import csv
import sys
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = Q(5, 2)
A = Q(355, 113)
LAMBDA = Q("1.2772585")


def nearest(a):
    return floor(a+Q(1, 2))


class Processor:
    def __init__(self, N):
        self.cap = N
        p = 0
        while 2**(2*p) < 2**22*N**3:
            p += 1
        self.p = p
        self.B = 2**p
        self.W = p+10
        while 2**self.W < p*1024*self.B:
            self.W += 1
        self.G = 2**self.W
        assert self.G <= self.B**2
        self.pi = 4*(self.series(Q(1, 2), True)+self.series(Q(1, 3), True))
        self.log8 = 12*self.series(Q(1, 3), False)

    def series(self, t, alternate):
        v = floor(t*self.G)
        assert abs(2*v) <= self.G
        square = Q(v*v, self.G**2)*(-1 if alternate else 1)
        result = 0
        for denominator in range(1, 2*self.p, 2):
            result += floor(Q(v, denominator))
            v = floor(square*v)
        return Q(result, self.G)

    def value(self, b):
        assert Q(".1") < Q(b, self.B) < Q(".16")
        t = Q(self.B-8*b, self.B+8*b)
        raw = (self.log8+4*self.series(t, False))/self.pi-R/2
        return Q(nearest(raw*self.B), self.B)

    def labels(self):
        h = 0
        while True:
            lower = 2000 if not h else 1370*3**h-10
            if lower**2 > self.cap:
                break
            yield h, lower, 4110*3**h-10, 663300*3**h
            h += 1

    def label(self, b0, b1):
        sq = 1/(self.value(b1)-self.value(b0))
        return max(h for h, lo, _, _ in self.labels() if not h or sq >= lo**2)

    def cuts(self, y, r, label, danger=False):
        width, bound = ((361, 996) if danger else
                        (310, 925) if label else (350, 990))
        middle = nearest(R*r)
        for n in range(max(10**7, middle-1), min(self.cap, middle+1)+1):
            d = abs(r-n/R)
            if 1000*d >= width:
                continue
            z = r*y+Q(n, 2)
            for I in (floor(z), floor(z)+1):
                if 1000*(A*abs(z-I)+LAMBDA*d) < bound:
                    yield label, n, I

    def commit(self, j, b0, pilot):
        y = self.value(b0)
        speed = (656667*3**j)/(self.value(pilot)-y)
        if j and speed < 3*(1370*3**j-8)**2+Q(1, 25):
            (_, _, h), = self.cuts(y, speed, j)
            return 1, h & 1
        bad = [h for _, _, h in self.cuts(y, 3*speed, j+1, True) if not h & 1]
        return 2, int(bool(bad))

    def read(self, b, far):
        y = self.value(b)
        gap = self.value(far)-y
        valid = []
        for h, lo, hi, m in self.labels():
            r = m/gap
            if (lo-2)**2 < r < (hi+2)**2:
                valid.extend(self.cuts(y, r, h))
        assert 1 <= len(valid) <= 2
        if len(valid) == 1:
            return valid[0]
        assert valid[0][0]+1 == valid[1][0]
        return valid[1-valid[1][2] % 2]


def load():
    path = HERE.parent/"539-adjacent"/"check.py"
    if not path.is_file():
        path = HERE/"replay539.py"
    spec = spec_from_file_location("replay539", path)
    assert spec is not None and spec.loader is not None
    checker = module_from_spec(spec)
    old = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(checker)
    finally:
        sys.dont_write_bytecode = old
    return checker


def margins(c):
    K, pi = c.K, c.PI
    c.margins()
    assert pi < A < pi+Q(1, 10**6)
    assert Q(96, 3)+Q(5*48, 9) < 60
    assert A*(Q(60, 1024)+Q(".5"))+10 < 12
    assert 2**22*10**21 > 2**90
    assert Q("3.95")**2 < R**3
    for time, limit in [("4", "3.78"), ("4.135", "4.05"),
                        ("4.32", "4.42"), ("4.5", "4.84")]:
        exp_upper = c.series(Q(time)/4, "exp")**2 + Q(1, 10**30)
        a = Q(".001")+exp_upper/Q("3.95")
        assert 2*a/(1-a/(K*2000))+12/(2048*Q("3.95")) < Q(limit)
    assert Q(".84077")+LAMBDA*Q(".058")+Q(".0099")+Q(".000001") < Q(".925")
    assert Q(".84077")+LAMBDA*Q(".1")+Q(".017")+Q(".000001") < Q(".99")
    assert Q(".925")+(LAMBDA+Q(".120001"))*Q(".0501") < Q(".996")
    diff = 3*Q(".6")*pi/(K-Q(".25"))+3*Q("7.56")*(1+Q(".35")/K)/2000
    assert diff+Q(".1002")*Q(".120001") < Q(".0235")
    assert Q(".99")+Q("2.125")*R**2/3162+Q(5, 8*2048) < 1
    assert c.F*pi*R/2 < Q(".56")
    assert Q("1.12")*736 < 825
    assert Q(6, 4472)+Q(825, 4096) < Q(1, 4)-Q(1, 2*10**7)


def tests(c):
    for h in (-1, 0, 1, 2, 5, 8, 10):
        n = 10**7+1+h if h < 1 else 5*(1370*3**h-10)**2//2
        N = 2**(n.bit_length())
        assert N//2 < n <= N
        proc = Processor(N)
        for case in range(5):
            for a in (-119, -60, 0, 19):
                H = c.cut(Q(n+1, 2)+Q(n*a, 2500)/c.PI) if a else n//2
                for sign in (-1, 1):
                    for shift in (-1, 0, 1):
                        def code(offset, polarity):
                            peak = c.peak(n, H+offset, case)
                            value = peak[0]+polarity*Q(99, 100)*c.budget(n)
                            bottom = c.cut(value*proc.B)
                            report = Q(8*bottom+4+shift, 8*proc.B)
                            c.feasible(peak, report, c.budget(n))
                            digit = nearest(report*proc.B)
                            assert digit == bottom+int(shift >= 0)
                            x = -2*c.log(report/c.F)
                            assert c.safe(Q(12, proc.B)-abs(proc.value(digit)*c.PI-x))
                            if offset == 0:
                                assert c.safe(x+Q(".12")) and c.safe(Q(".019998")-x)
                            return digit
                        starts = code(0, sign), code(1, -sign)
                        j = proc.label(*starts)
                        if h >= 1:
                            assert j == h-int(sign > 0)
                        m, L = 663300*3**j, 656667*3**j
                        branch, i = proc.commit(j, starts[0], code(L, sign))
                        b, far = starts[i], code(m+i, -sign)
                        reply = proc.read(b, far)
                        assert reply == (j, n, H+i)
                        yield (N, n, proc.p, case, a, sign, shift, H, j, m, L,
                               branch, i, b, far, *reply)


def controls(c):
    for power in (25, 32, 40, 48, 56, 60):
        N = 2**power
        bad = (N**3).bit_length()//2-12-int(power % 2 == 1)
        assert 2**(2*(bad+12)) <= N**3 < 2**(2*(bad+13))
        proc = Processor(N)
        def pure(n, offset, B):
            height = c.F*c.series(-c.PI*R*offset/(2*n), "exp")
            c.feasible(c.peak(n, n//2+offset, 0), height, c.budget(n))
            return c.cut(height*B+Q(1, 2))
        previous, run = None, 0
        for k in range(3*N//4, 3*N//4+2004, 2):
            j, m = max((j, m) for j, lo, _, m in proc.labels() if lo**2*R <= k)
            item = (j, m, *(pure(k, i, 2**bad) for i in (0, 1, m, m+1)))
            run = 1+run if previous == item else 1
            previous = item
            if run == 3:
                break
        assert run == 3
        messages = set()
        for n in range(k-4, k+1, 2):
            a = pure(n, 0, proc.B), pure(n, 1, proc.B)
            h = proc.label(*a)
            _, i = proc.commit(h, a[0], pure(n, 656667*3**h, proc.B))
            message = a[i], pure(n, 663300*3**h+i, proc.B)
            assert proc.read(*message) == (h, n, n//2+i)
            messages.add(message)
        assert len(messages) == 3
        yield N, bad, k-4, *previous, proc.p, len(messages)


def verify(name, columns, expected, size, verbose):
    with (HERE/name).open(newline="") as handle:
        reader = csv.reader(handle)
        assert next(reader) == columns.split()
        rows = [tuple(map(int, row)) for row in reader]
    assert len(rows) == len(expected) == size
    for row, truth in zip(rows, expected):
        assert row == truth, (row, truth)
        if verbose:
            print(name, *row)
    print("554", name, len(rows), "rows and integer decisions verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    source = load()
    margins(source)
    cols = "N n p case a sign shift H j m L branch i b far decoded count index"
    verify("tests.csv", cols, list(tests(source)), 840, args.details)
    cols = "N p_bad n j m b0 b1 bm bnext p separate"
    verify("controls.csv", cols, list(controls(source)), 6, args.details)
