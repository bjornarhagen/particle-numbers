"""313. Certified slow coefficients and numerical damped ring fields."""
import csv
from fractions import Fraction as Q
from math import ceil, cos, exp, floor, isqrt, pi, sin
from pathlib import Path

import numpy as np


S = 2**256
D = 10**6
ONE = (S, S)
ZERO = (0, 0)


def divide(pair, m):
    a, b = pair
    return a//m, -((-b)//m)


def scaled(x):
    return floor(S*x), ceil(S*x)


def times(m, p):
    a, b = p
    return (m*a, m*b) if m >= 0 else (m*b, m*a)


def add(p, q):
    return p[0]+q[0], p[1]+q[1]


def product(p, q):
    a, b = p
    c, d = q
    corners = a*c, a*d, b*c, b*d
    return min(corners), max(corners)


def mul(p, q):
    return divide(product(p, q), S)


def absolute(p):
    a, b = p
    return (0 if a <= 0 <= b else min(abs(a), abs(b))), max(abs(a), abs(b))


def square(p):
    return mul(absolute(p), absolute(p))


def root(p):
    a, b = p
    return isqrt(S*a), isqrt(S*b)+1


def coeff(a, b, j):
    lo = hi = 0
    for k in range(j+1):
        x, y = product(a[k], b[j-k])
        lo += x
        hi += y
    return divide((lo, hi), S)


def series(start, c, bound=False):
    # U,V,r,A,B,Y,P with V=U', P=Y'. For a Taylor remainder
    # majorant, replace all negative signs by plus signs.
    u, v, r, a, b, y, p = ([val] for val in start)
    sign = 1 if bound else -1
    r2, factor, source = [], [], []
    for j in range(64 if bound else 63):
        k = 16*(j+1)
        uu = coeff(u, u, j)
        r2.append(coeff(r, r, j))
        f = times(sign, add(uu, times(c, r2[j])))
        factor.append(add(ONE, f) if j == 0 else f)
        g = add(coeff(factor, u, j), divide(times(sign, v[j]), 2))
        if c == 2:
            source.append(add(coeff(u, a, j), divide(coeff(r, b, j), 4)))
            h = add(coeff(factor, y, j), coeff(r2, source, j))
            h = add(h, divide(times(sign, p[j]), 2))
        else:
            h = ZERO
        a.append(divide(uu, k))
        b.append(divide(coeff(u, r, j), k))
        u.append(divide(v[j], k))
        v.append(divide(g, k))
        r.append(divide(times(sign, r[j]), 4*k))
        y.append(divide(p[j], k))
        p.append(divide(h, k))
    return u, v, r, a, b, y, p


def evaluate(polys, x, tails):
    out = []
    for poly, err in zip(polys, tails):
        acc = ZERO
        for a in reversed(poly):
            acc = add(mul(x, acc), a)
        out.append(add(acc, (-err, err)))
    return out


def atan_inv(n):
    a = sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(64))
    b = a+Q(1, 129*n**129)
    return scaled(a)[0], scaled(b)[1]


def terminal(state):
    u, _, r, a, b, y, _ = state
    assert 2*u[1] < -S
    inverse = scaled(Q(S, u[1]))[0], scaled(Q(S, u[0]))[1]
    angle = mul(inverse, y)
    bound = add(add(square(a), times(9, a)), scaled(Q(81, 2)))
    bound = add(bound, divide(square(add(absolute(b), times(6, r))), 4))
    tail = times(4, mul(square(r), bound))
    return times(4, add(angle, (0, tail[1])))


def phase_tests(a, b, c, y, r):
    mean = times(4, y)
    primary = times(2, mul(r, absolute(c)))
    rest = mul(square(r), add(times(4, square(a)), square(b)))
    limit = root(add(add(square(mean), square(primary)), rest))
    return mean, primary, limit


def midpoint(p):
    return (p[0]+p[1])/(2*S)


def report(time, label, pair):
    lo, hi = divide(times(D, pair), S)
    return time, label, lo-1, hi+1


def slower(c):
    # The integer step index and the remainder are both certified.
    mach = add(times(16, atan_inv(5)), times(-4, atan_inv(239)))
    times_pi = [divide(times(k, mach), 2) for k in (1, 2, 4)]
    bounds = [times(b, ONE) for b in (2, 1, 1, 36, 6, 64, 128)]
    tails = [p[-1][1] for p in series(bounds, c, True)]
    start = [divide(ONE, 2), ZERO, ONE, ZERO, ZERO, ZERO, ZERO]
    samples, rows = [], []
    for j in range(256 if c == 2 else 101):
        assert absolute(start[5])[1] <= 32*S and absolute(start[6])[1] <= 64*S
        polys = series(start, c)
        for label, time in zip(("pi/2", "pi", "2pi"), times_pi):
            x = add(times(16, time), times(-j, ONE))
            if not 0 <= x[0] < S:
                continue
            assert x[1] <= S
            u, _, r, a, b, y, _ = evaluate(polys, x, tails)
            base = divide(times(17, time), 16)
            loss = add(ONE, times(-1, square(r)))
            integral = add(times(2, a), divide(times(2+c, loss), 2))
            cap = add(base, times(-1, integral))
            if c == 2:
                values = phase_tests(a, b, cap, y, r)
                for key, value in zip(("mean", "original", "rms"), values):
                    rows.append(report(label, key, value))
            samples.append(tuple(map(midpoint, (u, a, b, cap, y))))
        start = evaluate(polys, ONE, tails)
    assert len(samples) == 3
    if c == 2:
        rows.append(report("infinity", "angle", terminal(start)))
    return samples, rows


def fields(n, c, samples):
    size = 32
    carrier = np.exp(2j*pi*np.arange(size)/size)
    omega = n/4
    lap = -(omega*np.fft.fftfreq(size, 1/size))**2
    state = np.array([0.5+carrier, (c-1)*(-0.25+1j*omega)*carrier])
    steps = 128*n
    dt = 2*pi/steps
    times = steps//4, steps//2, steps

    def rhs(y):
        u, v = y
        acc = np.fft.ifft(lap*np.fft.fft(u))+(1-abs(u)**2)*u-v/2
        return np.array([v, acc])

    def rms(y):
        return np.sqrt(np.mean(abs(y)**2))

    for j in range(1, steps+1):
        a = rhs(state)
        b = rhs(state+dt*a/2)
        d = rhs(state+dt*b/2)
        e = rhs(state+dt*d)
        state += dt*(a+2*b+2*d+e)/6
        if j not in times:
            continue
        u, A, B, C, Y = samples[times.index(j)]
        t = 2*pi*j/steps
        r, tau = exp(-t/4), omega*t
        if c == 2:
            name = "traveling"
            w = np.exp(1j*tau)*carrier
            fast = r*w
            main = -0.5j*r*C*w
            other = 1j*r*(B*w*w/4-A*w.conjugate()/2)
        else:
            name = "standing"
            fast = r*cos(tau)*carrier
            main = r*(0.25+C/2)*sin(tau)*carrier
            other = -r*(A*sin(tau)*carrier.conjugate()/2+B*sin(2*tau)*carrier**2/8)
        error = state[0]-u-fast
        first = error-main/omega
        corrected = first-(other+1j*Y)/omega
        measured = np.mean(state[0])-u
        yield (name, n, 2*j/steps, rms(error), rms(first), rms(corrected),
               measured.real, measured.imag, 0, Y/omega)


def write(name, header, rows):
    with Path(__file__).with_name(name).open("w", newline="") as f:
        data = csv.writer(f, lineterminator="\n")
        data.writerow(header.split())
        for row in rows:
            data.writerow(format(x, ".15g") if isinstance(x, (np.floating, float))
                          else x for x in row)


def old_scores():
    prior = Path(__file__).resolve().parent
    if not (prior / "waves.csv").is_file():
        prior = prior.parent / "307-forcing"
    with (prior / "waves.csv").open(newline="") as f:
        errors = {int(r["n"]): float(r["rms_error"]) for r in csv.DictReader(f)
                  if r["launch"] == "traveling" and r["sites"] == "48"
                  and r["time_pi"] == "2" and int(r["n"]) >= 31}
    with (prior / "controls.csv").open(newline="") as f:
        controls = {int(r["n"]): float(r["worst_error"]) for r in csv.DictReader(f)
                    if r["launch"] == "traveling" and int(r["n"]) >= 31}
    assert errors == controls and sorted(errors) == [31, 32, 63, 64, 127, 128]
    scaled_errors = [n*x for n, x in errors.items()]
    assert min(scaled_errors) > 4
    print("307 traveling misses", sorted(errors), "scaled range",
          min(scaled_errors), max(scaled_errors))


def run():
    old_scores()
    results = []
    for c in (1, 2):
        samples, phase = slower(c)
        for n in (47, 50, 95, 98, 191, 194):
            results.extend(fields(n, c, samples))
    write("phase.csv", "time quantity lo hi", phase)
    write("fields.csv", "launch n time_pi old original_only corrected real imag pred_real pred_imag",
          results)
    print("313 saved", len(phase), "bounds and", len(results), "fresh fields")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
