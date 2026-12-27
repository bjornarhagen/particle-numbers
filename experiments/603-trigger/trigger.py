"""Detect a scattering sign with unknown observation time."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source601.py"
OLD = ROOT/"601-controls.csv"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"601-scatter"/"scatter.py"
if not OLD.exists():
    OLD = ROOT.parent/"601-scatter"/"controls.csv"
SPEC = spec_from_file_location("source601", SOURCE)
wave = module_from_spec(SPEC)
SPEC.loader.exec_module(wave)

ERRORS = (0., 1e-10, 1e-9, 1e-6)
START, STOP = 15/8, 17/8


class Curves(wave.Spectrum):
    def readings(self, den):
        self.r = self.q = den**-2
        rate = self.rate
        dt = 1/rate
        y = np.zeros((8, self.x.size))
        p = np.zeros_like(y)
        y[0] = 1
        before = wave.wave(self.x, 0)
        paths = {-1: [], 1: []}
        for i in range(17*rate//8+1):
            for rho in paths:
                c = self.mid
                far = c+6*(rate//4)
                factor = 0 if rho < 0 else self.r**2*self.q
                h = y[0, c]+factor*y[1, c]
                v = p[0, c]+factor*p[1, c]
                f = y[0, far]+factor*y[1, far]
                paths[rho].append((i/rate, h*h, 2*h*v, f*f))
            if i == 17*rate//8:
                break
            half = wave.wave(self.x, (i+.5)*dt)
            after = wave.wave(self.x, (i+1)*dt)
            a = self.field(y, before)
            b = self.field(y+dt*p/2, half)
            c = self.field(y+dt*p/2+dt**2*a/4, half)
            d = self.field(y+dt*p+dt**2*b/2, after)
            y += dt*p+dt**2*(a+b+c)/6
            p += dt*(a+2*b+2*c+d)/6
            before = after
        return {rho: np.array(v) for rho, v in paths.items()}


def wedge(a, b):
    return a[..., 0]*b[..., 1]-a[..., 1]*b[..., 0]


def directed(p, q):
    # Distance of any vertex of p to any segment of q. The
    # minimum of max(|x|,|y|) occurs at an endpoint or |x|=|y|.
    a = p[:, None]-q[None, :-1]
    b = np.diff(q, axis=0)[None, :]
    least = min(np.min(np.max(abs(a), axis=2)), np.min(np.max(abs(a-b), axis=2)))
    for sign in (-1, 1):
        slope = b[..., 0]+sign*b[..., 1]
        t = np.divide(a[..., 0]+sign*a[..., 1], slope,
                      out=np.zeros(a.shape[:2]), where=slope != 0)
        z = a-b*t.clip(0, 1)[..., None]
        least = min(least, np.min(np.max(abs(z), axis=2)))
    return least


def distance(p, q):
    if p.ndim == 1:
        return max(0., p.min()-q.max(), q.min()-p.max())
    x = np.diff(p, axis=0)[:, None]
    y = np.diff(q, axis=0)[None]
    d = q[None, :-1]-p[:-1, None]
    area = wedge(x, y)
    s = wedge(d, y)*np.sign(area)
    t = wedge(d, x)*np.sign(area)
    if np.any((area != 0) & (s >= 0) & (s <= abs(area)) & (t >= 0) & (t <= abs(area))):
        return 0.
    # For disjoint segments a minimum can always be moved to
    # an endpoint of one by linearity or translation.
    return min(directed(p, q), directed(q, p))


def first(path, threshold, direction):
    a = direction*(path[:, 1]-threshold)
    hit = (a[:-1] < 0) & (a[1:] >= 0)
    if not hit.any():
        return None
    i = np.argmax(hit)
    event = path[i]+(path[i+1]-path[i])*(-a[i]/(a[i+1]-a[i]))
    opposite = np.sum((a[:i] > 0) & (a[1:i+1] <= 0))
    return event, opposite


def refine(path, rate, parts=128):
    # Retain all measured vertices. Add 127 interpolated ones
    # on each side of tau=2 for the narrow event only.
    j = 2*rate
    pieces = [path[:j-1]]
    x = np.arange(parts)/parts
    basis = np.array([-x*(x-1)*(x-2)/6, (x+1)*(x-1)*(x-2)/2,
                      -(x+1)*x*(x-2)/2, (x+1)*x*(x-1)/6])
    for i in (j-1, j):
        pieces.append(basis.T @ path[i-1:i+3])
    return np.vstack([*pieces, path[j+1:]])


def measure(paths, den, threshold, rate, dense=True):
    direction = 1 if den == 1 else -1
    short = {}
    nominal = {}
    gain_hits = {}
    for sign, path in paths.items():
        sample = path[path[:, 0] >= START]
        assert np.min(direction*np.diff(sample[:, [1, 3]], axis=0)) > 0
        short[sign] = (sample[:, 1], sample[:, 1]-sample[:, 3],
                       sample[:, 1:3], sample[:, [1, 3]])
        if dense and den == 8:
            path = paths[sign] = refine(path, rate)
            segment = path[path[:, 0] >= START]
            assert np.min(direction*np.diff(segment[:, [1, 3]], axis=0)) > 0
        nominal[sign] = first(path, threshold, direction)
        gain_hits[sign] = np.zeros(2, int)

    tests, controls = {}, {}
    for kind in range(4):
        gap = distance(short[1][kind], short[-1][kind])
        bits = tuple(int(gap > (4 if kind == 1 else 2)*s) for s in ERRORS[1:])
        tests[den, kind] = (gap, *bits)

    pos, neg = nominal[1][0][2:], nominal[-1][0][2:]
    midpoint = (pos+neg)/2
    orientation = np.sign(pos-neg)
    for sign, path in paths.items():
        event, reverse = nominal[sign]
        assign = sign*orientation
        for gain in (.999, 1.001):
            hit = first(path, threshold/gain, direction)
            if hit is not None and START <= hit[0][0] <= STOP:
                gain_hits[sign] += assign*(gain*hit[0][2:]-midpoint) > 0
        for code, error in enumerate(ERRORS):
            left, right = [first(path, threshold+k*direction*error, direction)[0]
                           for k in (-1, 1)]
            assert START <= left[0] <= right[0] <= STOP
            # An earlier directed event anywhere in this band
            # would make an endpoint-only comparison invalid.
            before = path[path[:, 0] < START, 1]
            assert not np.any((direction*(before[1:]-before[:-1]) > 0) &
                              (direction*(before[1:]-threshold) >= -error) &
                              (direction*(before[:-1]-threshold) < error))
            inside = path[(path[:, 0] > left[0]) & (path[:, 0] < right[0])]
            readings = np.vstack((left, inside, right))[:, 2:]
            margins = np.min(assign*(readings-midpoint), axis=0)-error
            controls[den, code, sign] = (event[0], *event[2:], reverse,
                                         *margins, *gain_hits[sign])
    if dense:
        print("grid", rate, den, "tests", tests, "events", controls, flush=True)
    return tests, controls


def simulate(cells):
    model = Curves(cells)
    with OLD.open(newline="") as stream:
        old = {(int(r["den"]), int(r["t64"])): np.array([int(r["minus"]), int(r["plus"])])/1e14
               for r in csv.DictReader(stream)}
    tests, controls = {}, {}
    for den in (1, 8):
        paths = model.readings(den)
        far = np.max(abs(paths[1][:, 3]-paths[-1][:, 3]))
        diff = max(np.max(abs(np.array([p[t*model.rate//64, 1] for p in paths.values()])-v))
                   for (d, t), v in old.items() if d == den and t <= 136)
        print("far", far, "601", diff)
        assert far < 1e-10 and diff < 1e-9
        threshold = np.mean(old[den, 128])
        if den == 8:
            _, original = measure(paths, den, threshold, model.rate, dense=False)
            print("original polygon margin V", model.rate, original[8, 3, 1][4])
        a, b = measure(paths, den, threshold, model.rate)
        tests.update(a)
        controls.update(b)
    return tests, controls


def publish(name, header, small, large, places, keys):
    errors = {}
    output = []
    for key in sorted(large):
        row = [*key]
        for j, (x, y) in enumerate(zip(small[key], large[key], strict=True)):
            if j in places:
                bound = (1e-11 if key[0] == 8 else 1e-6) if j in keys else 1e-5
                errors[bound] = max(errors.get(bound, (0.,)), (abs(x-y), key, j, x, y))
                row.append(round(y*1e14))
            else:
                row.append(int(y))
        output.append(row)
    print(name, "changes by tolerance", errors, flush=True)
    assert all(v[0] < k for k, v in errors.items())
    with (ROOT/name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(output)


if __name__ == "__main__":
    low, high = simulate(64), simulate(128)
    publish("tests.csv", "den kind gap ok10 ok9 ok6", low[0], high[0], {0}, {0})
    publish("controls.csv", "den code sign tau V F reverse marginV marginF gainV gainF",
            low[1], high[1], {0, 1, 2, 4, 5}, {4, 5})
