"""Two independent ring arms, each with one signal and one detector wave."""

import csv
from cmath import exp
from math import erf, pi, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
COLS = ("mode g64 d total shift delta block_L block_D block_safe "
        "route_L route_D route_safe cos sin selected mixed").split()
SEEDS = ((.35, .35), (.10, .60), (0., 0.))
DRIFT = (0, 2, 6, 12)
PHASE = tuple(exp(1j*j*pi/8) for j in range(16))


def advance(state, g, duration, rate):
    # Classical RK4 specialized to accelerations independent of velocity.
    u, p, v, q = state
    h = 1/rate
    h2, h6, sq4, sq6 = h/2, h/6, h*h/4, h*h/6

    def accel(x, y):
        r, s = abs(x)**2, abs(y)**2
        return -(r+g*s)*x, -(2-g+g*r+16*s)*y

    for _ in range(duration*rate):
        a, e = accel(u, v)
        x, y = u+h2*p, v+h2*q
        b, f = accel(x, y)
        c, k = accel(x+sq4*a, y+sq4*e)
        x, y = u+h*p, v+h*q
        d, l = accel(x+2*sq4*b, y+2*sq4*f)
        u, v = x+sq6*(a+b+c), y+sq6*(e+f+k)
        p += h6*(a+2*(b+c)+d)
        q += h6*(e+2*(f+k)+l)
    return u, p, v, q


def invariants(state):
    u, p, v, q = state
    x, y = abs(u)**2, abs(v)**2
    energy = (abs(p)**2+abs(q)**2)/2 + x*x/4 + y + 4*y*y
    return energy, (u.conjugate()*p).imag, (v.conjugate()*q).imag


def interaction(state, g):
    u, _, v, _ = state
    return g*(abs(u)**2-1)*abs(v)**2/2


def arm(a, b, g, rate, errors):
    s = complex(a), 1j*a, complex(b), 1j*b*sqrt(2+16*b*b)
    energy, ju, jv = invariants(s)
    on = interaction(s, g)
    s = advance(s, g, 8, rate)
    off = -interaction(s, g)
    errors.append(abs(invariants(s)[0]-off-energy-on))
    record, last = {}, 0
    for d in DRIFT:
        s = advance(s, 0., d-last, rate)
        e, j, k = invariants(s)
        errors.extend((abs(e-(energy+on+off)), abs(j-ju), abs(k-jv)))
        record[d] = s
        last = d
    return record


def fringe(a, b):
    total = abs(a)**2+abs(b)**2
    c = 2*a.conjugate()*b/total
    ports = []
    for z in PHASE:
        plus, minus = abs(a+z*b)**2/2, abs(a-z*b)**2/2
        assert abs(plus+minus-total) < 1e-9
        assert abs((plus-minus)/total-(c*z).real) < 1e-9
        ports.append(plus)
    fit = sum(z.conjugate()*p for z, p in zip(PHASE, ports))/(4*total)
    assert abs(fit-c) < 1e-9
    return total, c, ports


def measure(records, mode, g64, d):
    # The seed order is known to both calibration classifiers. In the
    # swap case the detector charge reveals it without reading the signal.
    a, b = SEEDS[mode]
    left, right = records[a, 1][d], records[b, 1][d]
    u, v = left[0], right[0]
    if mode == 1:
        assert invariants(left)[2] < .5 < invariants(right)[2]
    total, c, ports = fringe(u, v)
    _, other, reversed_ports = fringe(v, u)
    assert abs(other-c.conjugate()) < 1e-9
    mixed = (c+other)/2
    for z, p, q in zip(PHASE, ports, reversed_ports):
        average = (p+q)/2
        assert abs(average-total*(1+(mixed*z).real)/2) < 1e-9
        # Add a separate fair coin. Each outcome includes both seed orders.
        coin_mass = sum(value/4 for value in (p, q))
        assert abs(coin_mass/.5-average) < 1e-9
    ref = exp(1j*(8+d))
    shift = sqrt((abs(u-ref)**2+abs(v-ref)**2)/2)
    delta = abs(left[2]-right[2])
    if mode != 1:
        assert abs(c-1) < 1e-9 and delta < 1e-9
    values = [mode, g64, d, total, shift, delta]
    for signal in (1., sqrt(2)):
        dist = sqrt(sum(abs(records[s, signal][d][2]-records[s, 0][d][2])**2
                        for s in (a, b)))
        score = erf(dist/(.08*sqrt(2)))
        if mode == 2 or g64 == 0:
            assert max(dist, shift, abs(c-1)) < 1e-9
        values.extend((dist, score, int(dist > .08)))
    return (*values, c.real, c.imag, abs(c), abs(mixed))


def simulate(rate):
    errors = []
    rows = [[], [], []]
    for g64 in (0, 1, 2, 4, *range(8, 129, 8)):
        records = {(b, a): arm(a, b, g64/64, rate, errors)
                   for b in (.35, .10, .60, 0.) for a in (0., 1., sqrt(2))}
        for mode in range(3):
            for d in DRIFT:
                rows[mode].append(measure(records, mode, g64, d))
    print("steps per unit", rate, "largest balance error", max(errors))
    assert max(errors) < 2e-7
    return rows


def predictions(matched, swap):
    passes = set()
    for x in matched:
        if min(x[7], x[10]) > .99 and x[8] and x[11] and x[4] > .1:
            passes.add((x[1], x[2]))
    g = sorted(k for k, d in passes if d == 0 and (k, 12) in passes)
    print("matched, partial then strong for block and route",
          [(any(0 < x[j] < .9 for x in matched),
            any(x[j] > .99 for x in matched)) for j in (7, 10)])
    print("matched persistence and disturbance g64", g)
    print("swap rescue g64,d", [(x[1], x[2]) for x in swap
                                if x[-1] < .15 and x[-2] > .9])


if __name__ == "__main__":
    coarse = simulate(384)
    fine = simulate(768)
    change = max(abs(x-y) for a, b in zip(coarse, fine)
                 for r, s in zip(a, b) for x, y in zip(r, s))
    print("largest change", change)
    assert change < 2e-7
    predictions(*fine[:2])
    for name, rows in (("tests.csv", fine[0]), ("controls.csv", fine[1]+fine[2])):
        with (ROOT/name).open("w", newline="") as handle:
            out = csv.writer(handle, lineterminator="\n")
            out.writerow(COLS)
            for row in rows:
                out.writerow(x if i in (0, 1, 2, 8, 11) else round(1e6*x)
                             for i, x in enumerate(row))
        print(name, len(rows))
