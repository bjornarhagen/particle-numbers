"""Reproduce the measurements with radial dynamics and midpoint extrapolation."""

import csv
from functools import lru_cache
from itertools import product
from math import ceil, cos, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
T = pi/sqrt(2)
SIGNS = (-1, 0, 1)
TIMES = (1, 2, 4, 8, 16)
UNITS = 10**12


def integrate(rate, u, p, duration, z=0., g=0, rest=False, fixed=False):
    # C=1+u, |v|=sqrt(z)*r. w2 is squared angular momentum per z^2.
    w2 = 0. if rest else 1+16*z

    def increment(q, step):
        x, y, r, b = q
        c = 1+x
        f = -c*(x*(2+x)+2*g*z*r*r)
        a = 0.
        if z:
            assert r > 0
            a = r*(1-16*z*r*r-2*g*(1 if fixed else c*c))+w2/(r*r*r)
        return step*y, step*f, step*b, step*a

    def add(q, k):
        return q[0]+k[0], q[1]+k[1], q[2]+k[2], q[3]+k[3]

    def midpoint(q, h, n):
        dt = h/n
        last, now = q, add(q, increment(q, dt))
        for _ in range(n-1):
            last, now = now, add(last, increment(now, 2*dt))
        end = add(last, increment(now, dt))
        return tuple((a+b)/2 for a, b in zip(end, now))

    def total(x, y, r, b):
        i = z*r*r
        src = z*(b*b+w2/(r*r))/2+4*(i-1/16)**2
        return energy(x, y)+src+g*(1+x)**2*i

    count = max(1, ceil(rate*duration))
    state = (u, p, 1., 0.)
    before = total(*state)
    for _ in range(count):
        previous = []
        for n in (2, 4, 6, 8):
            estimates = [midpoint(state, duration/count, n)]
            for j, low in enumerate(previous):
                factor = 1/((n/(n-2*j-2))**2-1)
                high = estimates[-1]
                estimates.append(tuple(a+(a-b)*factor for a, b in zip(high, low)))
            previous = estimates
        state = previous[-1]
    x, y, r, _ = state
    return x, y, z*r*r, abs(total(*state)-before)


def energy(x, p):
    return p*p/2+(x*(2+x))**2/4


@lru_cache(None)
def train(rate, x, h, start, code, fixed):
    g = int(code != 1)
    a, p, intensity, e1 = integrate(rate, 0., 0., h, x, g, code == 12, fixed)
    c, w, _, e2 = integrate(rate, a, p, start-h)
    stored = energy(c, w)
    reset = -stored if code == 2 else 0.
    if code == 2:
        c, w = 0., 0.
    return c, w, stored, reset, -g*(1+a)**2*intensity, max(e1, e2)


@lru_cache(None)
def pair(rate, x, y, h, start, code=0, fixed=False):
    u, p, stored, reset, off1, drift = train(rate, x, h, start, code, fixed)
    duration = h*{10: .95, 11: 1.05}.get(code, 1.)
    v, q, i, e = integrate(rate, u, p, duration, y, 1, code == 12, fixed)
    ledger = dict(on1=x, off1=off1, stored=stored, reset=reset, on2=(1+u)**2*y,
                  off2=-(1+v)**2*i, observer=energy(v, q), kick=i-y)
    return v, q, ledger, max(drift, e)


def direction(score):
    return int(score > .005)-int(score < -.005)


def reference(e, h):
    radius = sqrt(e/2)*100/h
    c = cos(.4/sqrt(2))
    return radius, int(radius < 5.5+6*c)-int(radius > 6+6.5*c)


def two(rate, key):
    if len(key) == 3:
        code = 0
    else:
        code, *key = key
    j, n, s = key
    x = (16-n if code == 3 else n-s+int(code == 4))/100
    y, h = n/100, j/32
    start = T+{5: T, 6: -1/16, 7: 1/16, 8: -.25, 9: .25}.get(code, 0.)
    u, p, fields, drift = pair(rate, x, y, h, start, code)
    level = -p/(2*h)
    e = fields["observer"]/h**2
    flags = dict(direction=direction(level), change=int(e > .0001))
    result = dict(velocity=level, novel=e, observer=fields["observer"])
    if code:
        a, b, _, err = integrate(rate, u, p, 3.)
        result.update(reset=fields["reset"], later=energy(a, b))
        drift = max(drift, err)
    else:
        fields.pop("reset")
        result.update(position=u/h**2, **fields)
    return result, flags, drift


def witness(rate, key, row):
    code, j, s = key
    y, start = row["Y"]/UNITS, row["d"]/UNITS
    u, p, _, drift = pair(rate, (y-s)/100, y/100, j/32, start)
    z = -complex(p, sqrt(2)*u)*1600/j
    target = (8+8j, complex(35, 43*sqrt(3))/13, (12+59j)/13)[code]
    solved = abs(z-target) < 1e-8
    valid = solved and 4 <= y <= 12 and start >= j/32
    return (dict(real=z.real, imag=z.imag, energy=energy(u, p)),
            dict(solved=int(solved), valid=int(valid)), drift)


def three(rate, key, control):
    j, s, k, a, site = key
    h = j/64
    if control:
        delay, z = 0., (0, 11.88, 12.12, 11.4, 12.6)[k-1]/100
    else:
        delay = (-1 if k < 0 else 1)*(0, 1/64, 1/32, 1/16, .1)[abs(k)]
        z = .12
    y = 4+4*site
    if site == 3:
        alpha = .4/sqrt(2)
        y = s/2+6*sin(alpha+sqrt(2)*abs(delay))/sin(alpha)
    u, p, _, e1 = pair(rate, (y-s)/100, y/100, h, T+a/5)
    u, p, _, e2 = integrate(rate, u, p, T+delay-h)
    w, q, i, e3 = integrate(rate, u, p, h, z, 1)
    r, b, _, e4 = integrate(rate, w, q, 3.)
    score, answer = reference(energy(w, q), h)
    values = dict(Y=y, score=score, before=energy(u, p), on=(1+u)**2*z,
                  off=-(1+w)**2*i, energy=energy(w, q), later=energy(r, b))
    return values, dict(answer=answer), max(e1, e2, e3, e4)


def data(src):
    i, ctrl = divmod(src, 10)
    suffix = "controls" if ctrl else "tests"
    file = ROOT/f"{suffix}{i}.csv"
    if not file.exists():
        folder = {632: "632-contrast", 635: "635-delay", 636: "636-reference"}[i]
        file = ROOT.parent/folder/(suffix+".csv")
    if i == 632:
        keys = product(TIMES, range(4, 13), SIGNS)
        if ctrl:
            keys = product(range(1, 13), (2, 4), range(4, 13), SIGNS)
    elif i == 635:
        keys = ((c, j, s) for c, j, s in product(range(3), TIMES, SIGNS)
                if c != 2 or s != 1)
    elif ctrl:
        keys = product((1, 4, 8), SIGNS, range(1, 6), (-2, 0, 2), range(3))
    else:
        keys = product(TIMES, SIGNS, range(-4, 5), (-2, 0, 2), range(4))
    with file.open(newline="") as f:
        for key, raw in zip(keys, csv.DictReader(f), strict=True):
            row = {k: int(v) for k, v in raw.items()}
            assert tuple(row.values())[:len(key)] == key
            yield key, row


def compare(row, values, flags):
    gap = max(abs(x-row[k]/UNITS) for k, x in values.items())
    return sum(x != row[k] for k, x in flags.items()), gap


def regression():
    for src in (6320, 6321, 6350, 6360, 6361):
        blocks = {}
        for key, row in data(src):
            def run(rate):
                if src < 6350:
                    return two(rate, key)
                if src == 6350:
                    return witness(rate, key, row)
                return three(rate, key, src == 6361)
            coarse, decisions, d1 = run(16)
            fine, flags, d2 = run(32)
            count, gap = compare(row, fine, flags)
            change = max(abs(fine[k]-coarse[k]) for k in fine)
            if src == 6320 and key == (1, 4, -1):
                assert compare(dict(row, direction=0), fine, flags)[0] == 1
                shifted = dict(row, velocity=row["velocity"]+10**8)
                assert compare(shifted, fine, flags)[1] > .00009
            if not (count == 0 and flags == decisions and gap < 1e-7
                    and change < 1e-6 and max(d1, d2) < 1e-8):
                raise AssertionError((src, key, count, flags, decisions, gap, change, d1, d2))
            b = blocks.setdefault(row["j"], [0]*6)
            b[0] += 1
            b[1] += len(flags)
            b[2] += count
            b[3] = max(b[3], ceil(gap*UNITS))
            b[4] = max(b[4], ceil(change*UNITS))
            b[5] = max(b[5], ceil(max(d1, d2)*10**15))
        for j in sorted(blocks):
            yield src, j, *blocks[j]


def challenges():
    for mode, j in product(range(7), TIMES):
        h = j/256
        start = T+(h if mode == 1 else 0)
        code = {3: 1, 4: 2}.get(mode, 0)
        right = binary = 0
        scores = set()
        delta = drift = kick = observed = difference = 0.
        for num, s in product((45, 65, 85, 105, 115), SIGNS):
            train_sign = {1: -1, -1: 0, 0: 1}[s] if mode == 5 else s
            x, y = (num-10*train_sign)/1000, num/1000
            _, p, f, error = pair(32, x, y, h, start, code, mode == 6)
            level = p/(2*h) if mode == 2 else -p/(2*h)
            label = direction(level)
            changed = f["observer"] > .0001*h*h
            scores.add((num, label, changed))
            right += label == s
            binary += changed == bool(s)
            delta = max(delta, abs(level-s/100))
            drift = max(drift, error)
            if mode == 6:
                _, velocity, true, _ = pair(32, x, y, h, T)
                kick = max(kick, abs(f["kick"]))
                observed = max(observed, abs(true["kick"]))
                difference = max(difference, abs(p-velocity)/(2*h))
        if mode == 6:
            print("No reaction", j, "kick false, true, score difference",
                  kick, observed, difference)
        yield mode, j, right, binary, len(scores), ceil(delta*UNITS), ceil(drift*10**15)


def write(name, header, records):
    with (ROOT/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(records)


if __name__ == "__main__":
    tests = list(regression())
    controls = list(challenges())
    print("Regression", len(tests), "rows", sum(r[2] for r in tests),
          "maxima", [max(r[i] for r in tests) for i in (5, 6, 7)])
    write("tests.csv", "source j rows votes mismatch gap12 refine12 drift15", tests)
    write("controls.csv", "mode j right change distinct delta12 drift15", controls)
