"""554. Integer-only camera and decoder after uniform peak quantization."""

import csv
import sys
from decimal import Decimal as D
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

HERE = Path(__file__).resolve().parent


def edge(h):
    return 2000 if h == 0 else 4110*3**(h-1)-10


def wait(h):
    return 663300*3**h


class Camera:
    """Use only a known ceiling, measured peak codes and local offsets."""

    def __init__(self, N):
        assert N >= 10**7
        self.N = N
        self.p = 11+((N**3-1).bit_length()+1)//2
        self.B = 1 << self.p
        self.W = self.p+(self.p-1).bit_length()+10
        self.G = 1 << self.W
        self.P = 4*(self.series(1, 2, -1)+self.series(1, 3, -1))
        self.offset = 12*self.series(1, 3, 1)

    def series(self, a, b, sign):
        r = self.G*a//b
        assert 2*abs(r) <= self.G
        y, total = r, 0
        for i in range(self.p):
            total += y//(2*i+1)
            y = (sign*y*r*r) >> (2*self.W)
        return total

    def coord(self, b):
        assert 0 < b < self.B
        y = self.series(self.B-8*b, self.B+8*b, 1)
        top = self.B*(4*(self.offset+4*y)-5*self.P)
        return (top+2*self.P)//(4*self.P)

    def label(self, first, second):
        gap = self.coord(second)-self.coord(first)
        assert gap > 0
        h = 0
        while edge(h+1)**2 <= self.N and gap*edge(h+1)**2 <= self.B:
            h += 1
        return h

    def candidates(self, y, d, steps, label, wide=False):
        speed = steps*self.B
        if wide:
            width, cap = 361, 996
        elif label:
            width, cap = 310, 925
        else:
            width, cap = 350, 990
        base = 5*speed//(2*d)
        for n in (base, base+1):
            if not 10**7 <= n <= self.N:
                continue
            freq = abs(5*speed-2*n*d)
            if 1000*freq >= 5*width*d:
                continue
            target = 2*steps*y+n*d
            index = (target+d)//(2*d)
            phase = abs(target-2*d*index)
            if (355*5*10**7*phase+12772585*226*freq
                    < 1130*10**4*cap*d):
                yield label, n, index

    def commit(self, j, first, pilot):
        y = self.coord(first)
        d = self.coord(pilot)-y
        steps = 99*wait(j)//100
        if j and 25*steps*self.B < (75*(edge(j)+2)**2+1)*d:
            (_, _, index), = self.candidates(y, d, steps, j)
            return 1, index % 2
        rival = self.candidates(y, d, 3*steps, j+1, True)
        return 2, int(any(i % 2 == 0 for _, _, i in rival))

    def read(self, first, far):
        y = self.coord(first)
        d = self.coord(far)-y
        alive = []
        h = 0
        while edge(h)**2 <= self.N:
            steps = wait(h)
            if (edge(h)-2)**2*d < steps*self.B < (edge(h+1)+2)**2*d:
                alive.extend(self.candidates(y, d, steps, h))
            h += 1
        assert 1 <= len(alive) <= 2
        return alive[0] if alive[-1][2] % 2 else alive[-1]


def load():
    source = HERE.parent/"539-adjacent"/"adjacent.py"
    if not source.is_file():
        source = HERE/"source539.py"
    spec = spec_from_file_location("adjacent539", source)
    assert spec is not None and spec.loader is not None
    solver = module_from_spec(spec)
    previous = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(solver)
    finally:
        sys.dont_write_bytecode = previous
    return solver


def measure(camera, at):
    first = [at(0), at(1)]
    j = camera.label(*first)
    m = wait(j)
    L = 99*m//100
    branch, i = camera.commit(j, first[0], at(L))
    b, far = first[i], at(m+i)
    return j, m, L, branch, i, b, far, *camera.read(b, far)


def tests(c):
    counts = [10**7, 10**7+1]+[5*edge(h)**2//2 for h in (1, 2, 5, 8, 10)]
    for n in counts:
        N = 1 << (n-1).bit_length()
        cam = Camera(N)
        for case in range(5):
            for a in (-119, -60, 0, 19):
                H = c.cut(D(n+1)/2+n*a/(1000*c.R*c.PI)) if a else n//2
                for sign in (-1, 1):
                    bias = D(".99")*sign/(D(n).sqrt()*n)
                    for shift in (-1, 0, 1):
                        def at(l):
                            v = c.sample(case, n, H+l, bias if l == 0 or l == L else -bias)
                            return (8*c.cut(v*cam.B)+4+shift+4)//8
                        L = -1
                        pair = at(0), at(1)
                        L = 99*wait(cam.label(*pair))//100
                        yield (N, n, cam.p, case, a, sign, shift, H, *measure(cam, at))


def coarse(c, n, bits):
    j = 0
    while D(n)/c.R >= edge(j+1)**2:
        j += 1
    m = wait(j)
    codes = tuple(c.cut((1 << bits)*c.sample(0, n, n//2+l, 0)+D(".5"))
                  for l in (0, 1, m, m+1))
    return j, m, *codes


def controls(c):
    for exponent in (25, 32, 40, 48, 56, 60):
        N = 1 << exponent
        bits = 3*exponent//2-12
        cam = Camera(N)
        for n in range(3*N//4, 3*N//4+2000, 2):
            common = coarse(c, n, bits)
            if not all(coarse(c, n+d, bits) == common for d in (2, 4)):
                continue
            messages = set()
            for k in (n, n+2, n+4):
                def at(l):
                    return c.cut(cam.B*c.sample(0, k, k//2+l, 0)+D(".5"))
                j, _, _, _, i, b, far, *reply = measure(cam, at)
                assert reply == [j, k, k//2+i]
                messages.add((b, far))
            yield N, bits, n, *common, cam.p, len(messages)
            break
        else:
            raise AssertionError(("unresolved search", N))


def write(name, header, data):
    with (HERE/name).open("w", newline="") as handle:
        table = csv.writer(handle, lineterminator="\n")
        table.writerow(header.split())
        table.writerows(data)
    print(name, len(data), "rows")


if __name__ == "__main__":
    source = load()
    rows, extra = list(tests(source)), list(controls(source))
    write("tests.csv", "N n p case a sign shift H j m L branch i b far decoded count index", rows)
    write("controls.csv", "N p_bad n j m b0 b1 bm bnext p separate", extra)
    print("misses", sum(r[-3:] != (r[8], r[1], r[7]+r[12]) for r in rows))
    print("used second", sum(r[12] for r in rows))
    print("distinct", [r[-1] for r in extra])
