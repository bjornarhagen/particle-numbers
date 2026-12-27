"""Replay the physical waves and separate polygon segments by their normals."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPLAY = HERE/"replay601.py"
REFERENCE = HERE/"601-controls.csv"
if not REPLAY.exists():
    REPLAY = HERE.parent/"601-scatter"/"check.py"
if not REFERENCE.exists():
    REFERENCE = HERE.parent/"601-scatter"/"controls.csv"
SPEC = spec_from_file_location("replay601", REPLAY)
scatter = module_from_spec(SPEC)
SPEC.loader.exec_module(scatter)


class Physical(scatter.Difference):
    def path(self, den, sign):
        self.q = 1/den**2
        a, b = scatter.bump(self.x-1)
        c, d = scatter.bump(-self.x-1)
        theta = a+sign*c
        wt = -b-sign*d
        y = np.array([np.ones_like(theta), np.cos(theta)/4, np.sin(theta)/4])
        p = np.array([np.zeros_like(theta), -wt*y[2], wt*y[1]])
        dt = 1/self.rate
        far = np.argmin(abs(self.x-6))

        def rhs(state):
            return np.array([state[1], self.physical(0., state[0])])

        z = np.stack([y, p])
        output = [(1., 0., 1.)]
        for _ in range(17*self.rate//8):
            k1 = rhs(z)
            k2 = rhs(z+dt*k1/2)
            k3 = rhs(z+dt*k2/2)
            k4 = rhs(z+dt*k3)
            z += dt*(k1+2*k2+2*k3+k4)/6
            u, v = z[:, 0, self.center]
            output.append((u*u, 2*u*v, z[0, 0, far]**2))
        return np.array(output)


def separate(a, b):
    # Minkowski difference of each two segments is a parallelogram.
    # Add a square of half-width r. Its edge normals are coordinate
    # axes and normals to those segments. Find the least r for which
    # all the half-planes contain the origin.
    ab = a[1:]-a[:-1]
    cd = b[1:]-b[:-1]
    offset = a[:-1, None]-b[None, :-1]
    worst = np.zeros(offset.shape[:2])
    for normal in (np.array([1., 0.]), np.array([0., 1.]),
                   ab[:, None, ::-1]*[1, -1], cd[None, :, ::-1]*[1, -1]):
        unit = normal/np.sum(abs(normal), axis=-1, keepdims=True)
        x = np.sum(unit*offset, axis=-1)
        y = np.sum(unit*ab[:, None], axis=-1)
        z = np.sum(unit*cd[None, :], axis=-1)
        lo = x+np.minimum(0, y)-np.maximum(0, z)
        hi = x+np.maximum(0, y)-np.minimum(0, z)
        worst = np.maximum(worst, np.maximum(lo, -hi))
    return np.min(worst)


def distances(left, right, rate):
    a, b = left[15*rate//8:], right[15*rate//8:]
    for x, y in ((a[:, 0], b[:, 0]), (a[:, 0]-a[:, 2], b[:, 0]-b[:, 2])):
        yield max(0, max(x.min(), y.min())-min(x.max(), y.max()))
    yield separate(a[:, :2], b[:, :2])
    yield separate(a[:, ::2], b[:, ::2])


def events(paths, rate, level, sense):
    base = 15*rate//8
    times = np.arange(17*rate//8+1)/rate
    if sense < 0:
        # Two cubic fits through four physical samples. Interpolate
        # the two intervals touching 2, keeping the original vertices.
        middle = 2*rate
        refined = {}
        for sign, path in paths.items():
            samples = np.column_stack((times, path))
            pieces = [samples[:middle-1]]
            for j in (middle-1, middle):
                coeff = np.linalg.solve(np.vander(np.arange(-1., 3.)),
                                        samples[j-1:j+3])
                part = np.vander(np.arange(128)/128, N=4) @ coeff
                part[0] = samples[j]
                pieces.append(part)
            data = np.vstack([*pieces, samples[middle+1:]])
            refined[sign] = data[:, 1:]
        times = data[:, 0]
        paths = refined
    nominal = {}
    for sign, path in paths.items():
        u, v, f = path.T
        assert np.all(sense*np.diff(u[base:]) > 0)
        assert np.all(sense*np.diff(f[base:]) > 0)
        front = sense*(u[:base+1]-level)
        reverse = np.count_nonzero((front[:-1] > 0) & (front[1:] <= 0))
        # Even under the allowed additive shifts,
        # no earlier rising (in oriented coordinates) step may hit.
        assert all(max(l, -1e-6) > min(r, 1e-6)
                   for l, r in zip(front[:-1], front[1:]) if l < r)
        curve = sense*u[base:]
        hit = np.interp(sense*level, curve, times[base:])
        nominal[sign] = (hit, np.array([np.interp(sense*level, curve, w[base:])
                                       for w in (v, f)]), reverse)
    target = (nominal[1][1]+nominal[-1][1])/2
    for sign, path in paths.items():
        tau, y, reverse = nominal[sign]
        polarity = np.sign(y-target)
        u = sense*path[base:, 0]
        costs = path[base:, 1:]
        gains = np.array([999, 1001])/1000
        hits = []
        for gain in gains:
            x = sense*level/gain
            record = np.array([np.interp(x, u, w) for w in costs.T])
            early = np.any((sense*path[:base-1, 0] < x) & (sense*path[1:base, 0] >= x))
            hits.append((u[0] <= x <= u[-1] and not early) & (polarity*(record*gain-target) > 0))
        for code, bias in enumerate((0., 1e-10, 1e-9, 1e-6)):
            span = sense*level+np.array([-bias, bias])
            assert u[0] < span[0] and u[-1] > span[1]
            # Project every vertex onto the permitted threshold interval.
            # Linear interpolation includes both ends and all interior vertices.
            clipped = np.clip(u, *span)
            samples = np.stack([np.interp(clipped, u, w) for w in costs.T], axis=1)
            margins = np.min((samples-target)*polarity, axis=0)-bias
            yield (code, sign), (tau, *y, reverse, *margins, *np.sum(hits, axis=0))


def run(cells, details):
    engine = Physical(cells)
    with REFERENCE.open(newline="") as f:
        reference = list(csv.DictReader(f))
    tests = {}
    controls = {}
    for den in [8, 1]:
        paths = {sign: engine.path(den, sign) for sign in [1, -1]}
        far = np.max(abs(paths[1][:, 2]-paths[-1][:, 2]))
        mismatch = 0.
        for row in reference:
            tick = int(row["t64"])
            if int(row["den"]) != den or tick > 136:
                continue
            for sign, key in ((1, "plus"), (-1, "minus")):
                value = paths[sign][tick*engine.rate//64, 0]
                mismatch = max(mismatch, abs(value-int(row[key])*1e-14))
            if tick == 128:
                level = (int(row["plus"])+int(row["minus"]))*5e-15
        if details:
            print(cells, den, "far", far, "601 mismatch", mismatch, flush=True)
        assert mismatch < 1e-9 and far < 1e-10
        for kind, gap in enumerate(distances(*paths.values(), engine.rate)):
            size = gap/(4 if kind == 1 else 2)
            tests[den, kind] = (gap, int(size > 1e-10), int(size > 1e-9), int(size > 1e-6))
        sense = -1 if den == 8 else 1
        for key, value in events(paths, engine.rate, level, sense):
            controls[den, *key] = value
    return tests, controls


def verify(name, header, width, low, high, details):
    changes = {}
    with (HERE/name).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        for key, raw in zip(sorted(high), rows, strict=True):
            assert tuple(map(int, raw[:width])) == key
            for j, (x, y, value) in enumerate(zip(low[key], high[key], raw[width:], strict=True)):
                discrete = j > 0 if width == 2 else j in (3, 6, 7)
                if discrete:
                    assert y == int(value), (name, key, j, y, value)
                    continue
                z = int(value)*1e-14
                if width == 3 and j in (4, 5):
                    assert (y > 0) == (z > 0)
                tol = 1e-5 if width == 3 and j <= 2 else (1e-6 if key[0] == 1 else 1e-11)
                for label, deviation in (("refine", abs(x-y)), ("cross", abs(z-y))):
                    changes[tol, label] = max(changes.get((tol, label), (0.,)),
                                               (deviation, key, j, x, y, z))
    if details:
        print(name, "errors", changes, flush=True)
    assert all(v[0] < t for (t, _), v in changes.items())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    a, b = run(64, details)
    c, d = run(128, details)
    assert len(c) == 8 and len(d) == 16
    verify("tests.csv", "den kind gap ok10 ok9 ok6", 2, a, c, details)
    verify("controls.csv", "den code sign tau V F reverse marginV marginF gainV gainF",
           3, b, d, details)
    print("603 verified eight polygon distances and sixteen event records")
