"""Propagate successive delay windows with explicit RK4 stage histories."""

import csv
import math
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OMEGA = math.sqrt(2)
T = math.pi/OMEGA
R = math.sqrt(1/32)
HEADER = "m N Y s k part limit score answer shifted heat work".split()


def impulse(x, y, k, part, damping):
    w = math.sqrt(2-damping*damping/4)

    def rotation(count):
        t = count*T
        u = math.sin(w*t)/w
        return math.exp(-damping*t/2)*complex(math.cos(w*t)-damping*u/2, OMEGA*u)

    total = x*rotation(k+1)
    for j in range(k):
        total += y*rotation(k-j)/32**j
    return abs(total+y*part/(2*32**k))


def answer(score):
    if score in (.5, 1.):
        return 9
    if score < .5:
        return 0
    return -1 if score > 1 else 1


@lru_cache(maxsize=None)
def shape(rate):
    return [math.sqrt(2/3)*math.sin(math.pi*i/(2*rate))**2
            for i in range(2*rate)] + [0.]


def derivative(state, f1, f2, gamma):
    x, p, q1, q2, _, _ = state
    c = 1+x
    b1, b2 = 2*f1+q1, 2*f2+q2
    factor = -2*c*c
    push = -2*c*(b1*b1+b2*b2)
    slope = (p, -c*x*(2+x)+push-gamma*p, factor*b1, factor*b2,
             gamma*p*p, push*p)
    return slope, f2+q2


def advance(state, dt, f1, f2, past, gamma):
    # Stage i sees precisely the stage i output of the preceding window.
    a, u = derivative(state, f1[0], f2[0]+R*past[0], gamma)
    at_b = tuple(v+dt*z/2 for v, z in zip(state, a))
    b, v = derivative(at_b, f1[1], f2[1]+R*past[1], gamma)
    at_c = tuple(y+dt*z/2 for y, z in zip(state, b))
    c, w = derivative(at_c, f1[1], f2[1]+R*past[2], gamma)
    at_d = tuple(y+dt*z for y, z in zip(state, c))
    d, z = derivative(at_d, f1[2], f2[2]+R*past[3], gamma)
    result = tuple(y+dt*(i+2*j+2*k+l)/6 for y, i, j, k, l in zip(state, a, b, c, d))
    return result, (u, v, w, z)


def trajectory(rate, key):
    m, n, y, s = key
    h = 1/n
    x = y-s
    gamma = m/1000
    scale = 2*(.01*h)**2
    a, b = math.sqrt(.01*x), math.sqrt(.01*y)
    pulse = shape(rate)
    steps = math.ceil((T-h)*rate)
    blank = (0., 0., 0.)
    delayed = [(0.,)*4]*(steps+rate)
    state = (0.,)*6
    for window in range(8):
        for i in range(rate):
            f1 = f2 = blank
            if window < 2:
                samples = pulse[2*i:2*i+3]
                if window:
                    f2 = tuple(b*z for z in samples)
                else:
                    f1 = tuple(a*z for z in samples)
            state, delayed[i] = advance(state, h/rate, f1, f2, delayed[i], gamma)
            if window >= 2 and i+1 in (rate//2, rate):
                part = (i+1)*2//rate
                k = window-1
                u, p, _, _, heat, work = state
                energy = p*p/2+(u+u*u/2)**2
                score = math.sqrt(energy/scale)
                values = (impulse(x, y, k, part, gamma), score,
                          answer(score), answer(score-.123), heat/scale, work/scale)
                yield (*key, k, part), values
        if window < 7:
            for i in range(rate, rate+steps):
                state, delayed[i] = advance(state, (T-h)/steps, blank, blank,
                                            delayed[i], gamma)


def run(rate):
    rows = {}
    for key in product((0, 1, 15, 30), (512, 8192), (4, 7, 9, 12), (-1, 0, 1)):
        rows.update(trajectory(rate, key))
    worst = max((abs(r[1]**2+r[4]-r[5]), key) for key, r in rows.items())
    print(rate, len(rows), "balance", worst, flush=True)
    assert worst[0] < 1e-5
    return rows


def save(low, high):
    for i in (0, 1, 4, 5):
        error = max((abs(low[k][i]-high[k][i]), k) for k in high)
        print(HEADER[i+6], "refinement", error)
        assert error[0] < {0: 1e-10, 1: 1e-6}.get(i, 1e-5)
    for name, damped in (("tests.csv", False), ("controls.csv", True)):
        with (ROOT/name).open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(HEADER)
            for key, row in high.items():
                if bool(key[0]) != damped:
                    continue
                out = [v if i in (2, 3) else round(v*1e12) for i, v in enumerate(row)]
                score = out[1]/1e12
                assert row[2:4] == low[key][2:4] == (answer(score), answer(score-.123))
                writer.writerow((*key, *out))


if __name__ == "__main__":
    save(run(160), run(320))
