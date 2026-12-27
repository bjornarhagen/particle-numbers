"""558. Stream physical-clock frames and interpolate only the four required peaks."""

import csv
import sys
from decimal import Decimal as D, getcontext
from importlib.util import module_from_spec, spec_from_file_location
from math import ceil, comb, factorial, floor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
getcontext().prec = 105
ROWS = ((12000000, 10000003, 1, -7, -1),
        (12000000, 10101024, 3, 0, 1),
        (12000000, 11876543, 5, 1, -1),
        (48000000, 42631246, 7, -2, 1))
RAW = 1 << 56
MESH = 1 << 18
R = D("2.5")


def load():
    path = ROOT.parent/"554-precision"/"precision.py"
    if not path.is_file():
        path = ROOT/"source554.py"
    spec = spec_from_file_location("precision554", path)
    assert spec is not None and spec.loader is not None
    module = module_from_spec(spec)
    old = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = old
    return module


def arc(n):
    return sum(D((-1)**j)/((2*j+1)*n**(2*j+1)) for j in range(90))


PI = 16*arc(5)-4*arc(239)


def trig(x, sine):
    assert abs(x) < 2
    term = D(1) if not sine else x
    total = term
    for j in range(2+sine, 98, 2):
        term *= -x*x/(j*(j-1))
        total += term
    return total


class Source:
    """Only this simulator sees the winding and launch phase."""

    def __init__(self, N, n, phase, sign):
        self.n = n
        self.k = n/R
        self.den = 128*N
        self.phase = phase
        self.jitter = sign*D(".01")/(n*D(n).sqrt())

    def frame(self, index):
        p = 8*index+self.phase
        cycles, rem = divmod(self.n*p+self.den//2, self.den)
        angle = self.jitter*(-1)**index
        t = PI*R*p/self.den+angle/self.k
        z = PI*(rem-self.den//2)/self.den+angle
        cosine = trig(z, 0)
        a = (-t/2).exp()
        c = (17*t+24*a-56)/32
        sample = a*cosine*(cosine+2*c/self.k*trig(z, 1))
        sample += 8*self.jitter*(-1)**cycles*cosine
        code = sample*RAW+D(".5")
        assert floor(code-D("1e-50")) == floor(code+D("1e-50"))
        return floor(code)

    def lows(self, frames):
        """Emit only distinct low events separated by a high gate."""
        previous = 2
        chunk = 1 << 18
        k = float(self.k)
        jitter = float(self.jitter)
        for offset in range(0, frames, chunk):
            j = np.arange(offset, min(frames, offset+chunk), dtype=np.int64)
            p = 8*j+self.phase
            angle = (1-2*(j & 1))*jitter
            t = p*(2.5*np.pi/self.den)+angle/k
            # The largest integer product fits int64. Avoid a long floating clock.
            z = (p*self.n % (2*self.den))*(np.pi/self.den)+angle
            a = np.exp(-t/2)
            c = (17*t+24*a-56)/32
            cosine = np.cos(z)
            values = a*cosine*(cosine+(2/k)*c*np.sin(z))+8*jitter*cosine
            state = (values <= .04).astype(np.int8)+2*(values >= .10).astype(np.int8)
            close = (abs(values-.04) < 1e-10) | (abs(values-.10) < 1e-10)
            for index in np.flatnonzero(close):
                code = self.frame(offset+int(index))
                state[index] = int(25*code <= RAW)+2*int(10*code >= RAW)
            changes = np.flatnonzero((state != 0) & (state != np.roll(state, 1)))
            if state[0] and (not len(changes) or changes[0] != 0):
                changes = np.insert(changes, 0, 0)
            if not len(changes):
                continue
            typed = state[changes]
            toggled = np.r_[typed[0] != previous, typed[1:] != typed[:-1]]
            previous = typed[-1]
            yield offset+changes[toggled & (typed == 1)]


def bases():
    # Multiply all Lagrange polynomials by the same 21! denominator.
    rows = []
    for site in range(-10, 12):
        c = [(-1)**(11-site)*comb(21, site+10)]
        for node in range(-10, 12):
            if node != site:
                c = [a-node*b for a, b in zip([0]+c, c+[0])]
        rows.append(c)
    return list(zip(*rows))


BASIS = bases()
DEN = factorial(21)*MESH**21*RAW


def interpolate(codes):
    coefficients = [sum(a*b for a, b in zip(row, codes, strict=True))
                    for row in BASIS]
    scaled = [v*MESH**(21-j) for j, v in enumerate(coefficients)]
    def value(i):
        s = 0
        for v in reversed(scaled):
            s = s*i+v
        return s
    upper = 2*coefficients[2]+sum(j*(j-1)*max(0, v)
                                 for j, v in enumerate(coefficients) if j > 2)
    if upper >= 0:
        print("exhaustive mesh")
        return max(value(j) for j in range(MESH+1))
    lo, hi = 0, MESH
    while lo < hi:
        mid = (lo+hi)//2
        if value(mid) < value(mid+1):
            lo = mid+1
        else:
            hi = mid
    return value(lo)


def peak(frame, start, stop, ready):
    codes = {j: frame(j) for j in range(start, stop+1)}
    best = max(codes, key=codes.get)
    assert 10*codes[best] >= RAW and best+11 <= ready
    for index in range(best-11, best+12):
        if index not in codes:
            codes[index] = frame(index)
    grid = [codes[index] for index in range(best-11, best+12)]
    return codes[best], max(interpolate(grid[:-1]), interpolate(grid[1:]))


def rounded(value, unit, B):
    return (2*value*B+unit)//(2*unit)


def camera(proc, blocks, frame, trigger):
    # Consume only gate events and local slices of the fixed sample stream.
    # The absolute event numbers are recorded separately for validation.
    H, offset, target = None, None, 0
    count = 0
    previous = before = None
    records, codes = [], []
    for lows in blocks:
        prior = count
        count += len(lows)
        if len(records) == 4:
            continue
        if H is None:
            start = int(lows.searchsorted(trigger))
            if start == len(lows):
                continue
            H = prior+start+1
            lows = lows[start:]
            offset = 0
        for index in lows:
            now = int(index)
            if offset == target+2:
                raw, interpolated = peak(frame, before, previous, now)
                records.append((target, raw, interpolated))
                codes.append(rounded(interpolated, DEN, proc.B))
                if len(codes) == 1:
                    target = 1
                elif len(codes) == 2:
                    j = proc.label(*codes)
                    m = 663300*3**j
                    L = m*99//100
                    target = L
                elif len(codes) == 3:
                    branch, i = proc.commit(j, codes[0], codes[2])
                    assert offset < m
                    target = m+i
                else:
                    break
            before, previous = previous, now
            offset += 1
    assert len(records) == 4
    b, far = codes[i], codes[-1]
    return (count, H, j, m, L, branch, i, b, far, *proc.read(b, far)), records


def trial(settings, lib):
    N, n, phase, a, sign = settings
    stream = Source(N, n, phase, sign)
    proc = lib.Camera(N)
    frames = 16*N*572//1000
    trigger = 16*N*(500+a)//1000
    info, records = camera(proc, stream.lows(frames), stream.frame, trigger)
    H = info[1]
    scale = n*D(n).sqrt()
    errors, raw_codes, bad = [], [], 0
    for offset, raw, fitted in records:
        center = (-PI*R*(H+offset)/(2*n)).exp()
        raw_codes.append(rounded(raw, RAW, proc.B))
        bad += int(abs(D(raw)/RAW-center)*scale > D("1.01"))
        errors.append(abs(D(fitted)/DEN-center)*scale)
    estimate = max(errors)*10**6
    assert ceil(estimate-D("1e-40")) == ceil(estimate+D("1e-40"))
    first, second = raw_codes[:2]
    label = proc.label(first, second) if proc.coord(second) > proc.coord(first) else -1
    # At one frame per return, bright or dark phases stay in their own gate.
    assert (-D("4.49")/2).exp()-2/stream.k > D(".10") and 2/stream.k < D(".04")
    return (*settings, frames, *info, ceil(estimate)), (N, n, bad, label, 0, 0)


def write(name, header, rows):
    with (ROOT/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    model = load()
    cases, controls = [], []
    for settings in ROWS:
        row, extra = trial(settings, model)
        print("stream", row, "controls", extra, flush=True)
        cases.append(row)
        controls.append(extra)
    columns = "N n phase a sign frames gates H j m L branch i b far decoded count index error"
    write("tests.csv", columns, cases)
    write("controls.csv", "N n raw_bad raw_label aligned_low offset_high", controls)
