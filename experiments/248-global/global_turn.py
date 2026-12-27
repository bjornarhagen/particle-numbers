"""Exclude every other zero at the critical launch. Run python run.py 248."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, lcm
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent


def dependency(name, folder, filename):
    path = HERE/name
    return path if path.is_file() else HERE.parent/folder/filename


WAVE = run_path(str(dependency("persist.py", "156-persist", "persist.py")))
BOUND = dependency("bounds246.csv", "246-critical", "bounds.csv")
S, Q = 2**80, 2**128
MULT = lcm(*range(1, 50))
DEN = 256*S**3*MULT


def write(name, fields, rows):
    header = fields.split()
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            assert len(row) == len(header)
            writer.writerow(row)


def launch():
    with BOUND.open(newline="") as stream:
        data = {r["name"]: (F(int(r["lo80"]), S), F(int(r["hi80"]), S))
                for r in csv.DictReader(stream)}
    lo, hi = data["b_star"]
    first, last = data["T_star"]
    assert lo <= hi and F(35, 8) < first <= last < F(141, 32)
    center = F(((lo+hi)*2**47+F(1, 2))//1, 2**48)
    eta = max(abs(lo-center), abs(hi-center))
    pos, vel = WAVE["launch"](128, 16, S)
    for sign in (-1, 1):
        vel[128+2*sign] = int(sign*center*S/32)
    rows = [(name, value, "") for name, value in
            zip(("lo", "hi", "first", "last", "center", "eta"),
                (lo, hi, first, last, center, eta))]
    return pos, vel, eta, rows


def norms(data):
    result = {}
    for t in range(3):
        for x in range(5-t):
            total = 0
            for j, row in enumerate(data):
                fac = (1, 16*j, 256*j*(j-1))[t]
                total += fac*sum(abs(m**x*a) for m, a in enumerate(row, -128))
            result[t, x] = F(total, S*4**x)
    return result


def up(x):
    return F(ceil(x*Q), Q)


def derivatives(old, e, m, cost):
    dx, xx, xxx = old
    dx = up(dx+27*e/16+28*cost)
    xx = up(xx+(27*dx+18*e*m[0, 1])/16+28*96*cost)
    part = 18*e*m[0, 2]+18*dx*(2*m[0, 1]+dx)+6*e*m[0, 1]**2
    xxx = up(xxx+(27*xx+part)/16+28*96**2*cost)
    return dx, xx, xxx


@lru_cache(maxsize=512)
def chart(j, q, reflect):
    y, d = 2*j+1, 2 << q
    a, b, c = d*d-y*y, 2*y*d, y*y+d*d
    if reflect:
        a = -a
    real, imag = [], []
    x, z, weight = 1, 0, c**128
    for _ in range(129):
        real.append(weight*x)
        imag.append(weight*z)
        x, z = x*a-z*b, z*a+x*b
        weight //= c
    return real, imag, c**128


def initial(step, side):
    if step == 71 and side == 0:
        yield -1, 0, 1, 0, 6
        for k in range(1, 7):
            yield k, 0, 1, 1, k
        yield 7, 1, 1, 0, 0
    else:
        yield 0, 0, 0, 0, 0


def cover(step, data, m, e, d):
    @lru_cache(maxsize=128)
    def time(i, p):
        a, b = 2*i+1, 2 << p
        powers = [a**r*b**(16-r) for r in range(17)]
        speeds = [0]+[16*r*powers[r-1] for r in range(1, 17)]
        c, v = [], []
        for col in zip(*data):
            c.append(sum(x*w for x, w in zip(col, powers)))
            v.append(sum(x*w for x, w in zip(col, speeds)))
        return c, v, S*b**16

    for side in (0, 1):
        for part, *start in initial(step, side):
            stack = [start]
            visits = ok = bad = depth_t = depth_y = 0
            margin = None
            while stack:
                i, p, j, q = stack.pop()
                visits += 1
                depth_t, depth_y = max(depth_t, p), max(depth_y, q)
                ht, hx = F(1, 32 << p), F(4, 1 << q)
                c, v, base = time(i, p)
                cos, sin, unit = chart(j, q, side)
                den = base*unit
                if part == -1:
                    # R_t, I_xt, R_xx, I_xxx all use cosines, with signed modes.
                    errors = d[0]+e/4, d[1]+d[0]/4, d[1], d[2]
                    targets = (1, 0, -1), (1, 1, -1), (0, 2, 1), (0, 3, -1)
                    signed = []
                    for (t, x, sign), error in zip(targets, errors):
                        values = v if t else c
                        value = sum(k**x*y*cos[abs(k)] for k, y in enumerate(values, -128))
                        variation = m[t+1, x]*ht+m[t, x+1]*hx
                        signed.append(F(sign*value, den*4**x)-variation-error)
                    gap = min(signed)
                else:
                    real = imag = rt = it = rx = ix = 0
                    for k, (a, b) in enumerate(zip(c, v), -128):
                        re = cos[abs(k)]
                        im = sin[k] if k >= 0 else -sin[-k]
                        ar, ai = re*a, im*a
                        real += ar
                        imag += ai
                        rt += re*b
                        it += im*b
                        rx -= k*ai
                        ix += k*ar
                    best = max(abs(real)-abs(rt)*ht-abs(rx)*hx/4,
                               abs(imag)-abs(it)*ht-abs(ix)*hx/4)
                    rest = (m[2, 0]*ht**2+2*m[1, 1]*ht*hx+m[0, 2]*hx**2)/2
                    gap = best/den-rest-e
                if gap > 0:
                    ok += 1
                    spare = gap*S//1
                    margin = spare if margin is None else min(spare, margin)
                elif p == q == 22:
                    bad += 1
                elif p < 22 and (ht >= hx or q == 22):
                    stack.extend((2*i+k, p+1, j, q) for k in range(2))
                else:
                    stack.extend((i, p, 2*j+k, q+1) for k in range(2))
            yield step, side, part, visits, ok, bad, depth_t, depth_y, margin
    time.cache_clear()


def run():
    pos, vel, eta, terminal = launch()
    y, wider = int(eta*Q), Q >> 26
    assert F(y, Q) == eta
    d = eta, eta/2, eta/4
    steps, boxes = [], []
    failure = 0
    for step in range(1, 209):
        data, bound = WAVE["build"](128, 16, 16, S, pos, vel)
        assert 0 <= bound[1] <= bound[0] <= 6*S*S
        status, y = WAVE["advance"](y, bound, 16, S, MULT)
        assert status == "pass"
        if not failure:
            result, wider = WAVE["advance"](wider, bound, 16, S, MULT)
            if result != "pass":
                assert result == "error"
                failure = step
        m = norms(data)
        e = F(5*y, Q)
        if step <= 71:
            d = derivatives(d, e, m, F(bound[2], DEN))
        else:
            d = ("", "", "")
        steps.append((step, *bound, y, wider, m[0, 1], m[0, 2], *d))
        if failure:
            wider = ""
        boxes.extend(cover(step, data, m, e, d))
        pos, vel = WAVE["join"](data)
        if step % 16 == 0:
            print("248 verified through time", step//16,
                  "unresolved", sum(row[5] for row in boxes), flush=True)
    j, root, _, energy, _ = WAVE["target"](128, 16, S, pos, vel)
    upper = F(88, 7)*(F(root, S)+F(6, 4096))**2
    terminal.extend([("stress_failure_step", failure, int(bool(failure))),
                     ("J_scaled", j, ""), ("root80", root, ""),
                     ("energy", upper, energy), ("strict", upper, int(upper < F(".925")))])
    write("steps", "step upper lower integral Y128 stress128 M01 M02 d1 d2 d3", steps)
    write("boxes", "step chart part visited resolved failed t_depth y_depth margin80", boxes)
    write("terminal", "metric value passed", terminal)
    print("248 energy upper", float(upper), "stress failure step", failure, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
