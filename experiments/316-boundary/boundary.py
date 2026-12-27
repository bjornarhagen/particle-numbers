"""Continue the certified trajectory and isolate the slowly decaying mode."""
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt, lcm
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parent
D = 1 << 128
S = 1 << 80
RHO = isqrt(15*D*D//16)
K, DEG, RATE = 64, 12, 8
MULTIPLE = lcm(*range(1, 3*DEG+2))
DISPLAY = 10**12


def source(alias, original):
    local = BASE/alias
    return local if local.is_file() else BASE.parent/original


def initial(driver):
    csv.field_size_limit(1_000_000)
    with source("steps156.csv", "156-persist/steps.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            if row["id"] == "2" and row["step"] == "208":
                y = int(row["Y128"])
                break
        else:
            raise ValueError("Missing step 208")
    with source("propagation.csv", "168-scale/propagation.csv").open(newline="") as f:
        for j, row in enumerate(csv.DictReader(f), 209):
            assert int(row["step"]) == j
            costs = tuple(int(row[key]) for key in ("upper", "lower", "integral"))
            status, y = driver["advance"](y, costs, 16, S, lcm(*range(1, 50)))
            assert status == "pass"
    assert j == 320
    flat = list(map(int, row["coefficients"].split()))
    assert len(flat) == 257*17
    wave, slope = driver["join"]([flat[i:i+257] for i in range(0, len(flat), 257)])
    # Y² for the discarded modes in units of 1/(16 S²).
    total = sum((64*v+x)**2+(n*n+36)*x*x
                for n, (x, v) in enumerate(zip(wave, slope), -128) if abs(n) > K)
    y += driver["root"](total*(D//(4*S))**2)
    assert y*4096 < D
    keep = slice(128-K, 129+K)
    return wave[keep], [2*x for x in slope[keep]], y


def slow_constants():
    lo = isqrt(229*D*D)
    hi = lo+1
    t = [F((lo-15*D)//2, D), F((hi-15*D+1)//2, D)]
    lower = isqrt((lo-15*D)*D//16)
    upper = isqrt((hi-15*D)*D//16-1)+1
    nu = [F(lower, D), F(upper, D)]
    assert 0 < t[0] < t[1] < 1
    assert F(9, 100) < nu[0] <= nu[1] < F(1, 10)
    assert F(13, 240) > F(23, 100)**2 and F(13, 60) > F(1, 16)
    assert F(108, 100)**2 > F(15, 13)
    assert F(100, 23)**2+8*F(22, 7)*F(100, 23)*F(108, 100) < 12**2
    delta = F(12, 20000)
    assert -F(1, 4)+(F(1, 16)+6*delta+3*delta**2)/F(46, 100) < -F(1, 10)
    assert 12*(3+delta)/F(23, 100) < 160
    assert 160/(F(1, 5)-F(16, 100)) == 4000
    assert 1+nu[1]/F(23, 100) < F(3, 2)
    return t, nu


def propagate(error, poly, integral):
    if error is None:
        return None
    x, y = D//2048+1, D//2048
    for j, row in enumerate(poly):
        h = {i+1: a*(D//S) for i, a in enumerate(row, -K)}
        x += abs(h[0]+(RHO if j == 0 else 0))
        for n in range(1, K+2):
            x += abs(h[n]+h.get(-n, 0))
            y += abs(h[n]-h.get(-n, 0))
    a, b = F(x, D), F(y, D)
    lip = 6*a+2*b+3*(a*a+b*b)
    g = -F(1, 4)+(F(1, 16)+lip)/F(46, 100)
    cost = F(integral*D, 16*RATE*S**3*MULTIPLE)
    if g >= 8*RATE:
        return None
    if g >= 0:
        next_error = ceil(((8*RATE+g)/(8*RATE-g))**4*(error+cost))
    else:
        next_error = ceil(error/(1-g/RATE)+cost)
    if 12*2048*max(next_error, error+cost) >= D:
        return None
    return next_error


def capture(time, wave, slope, error, constants, root):
    if error is None:
        return [time, None, None, None, None, None, None]
    h = {n+1: x*(D//S) for n, x in enumerate(wave, -K)}
    h[0] += RHO
    v = {n+1: x*RATE*(D//S) for n, x in enumerate(slope, -K)}
    # 16 D² E². Twice the squared real part is the sum of
    # h_n times (h_n+h_{-n}) in rotated coordinates.
    square = sum((4*v[n]+x)**2+((n-1)**2-1)*x*x+15*x*(x+h.get(-n, 0))
                 for n, x in h.items())
    energy = (root(square)+3)//4
    upper = ceil(F((energy+error+2)*DISPLAY, D))

    def project(t, nu):
        a = v[1]+(F(1, 4)+nu)*h[1]
        b = v[-1]+(F(1, 4)+nu)*h[-1]
        return (t*(a+b)+(a-b))/(2*D)

    t_range, nu_range = constants
    values = [project(t, nu) for t in t_range for nu in nu_range]
    allowance = F(3*error, 2*D)
    left = floor((min(values)-allowance)*DISPLAY)
    right = ceil((max(values)+allowance)*DISPLAY)
    if upper*20000 > DISPLAY:
        return [time, upper, left, right, None, None, None]
    extra = ceil(F(4000*upper**2, DISPLAY))
    sign = int(left > extra)-int(right < -extra)
    return [time, upper, left, right, left-extra, right+extra, sign]


def main():
    driver = run_path(str(source("persist.py", "156-persist/persist.py")))
    constants = slow_constants()
    wave, slope, error = initial(driver)
    print("316 starting continuation, error times 2^128", error, flush=True)
    control = error
    first_failure = None
    signs = set()
    with (BASE/"steps.csv").open("w", newline="") as f, (BASE/"capture.csv").open("w", newline="") as g:
        steps = csv.writer(f, lineterminator="\n")
        capture_table = csv.writer(g, lineterminator="\n")
        steps.writerow("step upper lower integral E128 control coefficients".split())
        capture_table.writerow("time H12 R_lower R_upper C_lower C_upper sign".split())
        for j in range(1, 417):
            poly, costs = driver["build"](K, DEG, RATE, S, wave, slope)
            error = propagate(error, poly, costs[2])
            status = ""
            if first_failure is None:
                status, control = driver["advance"](control, costs, RATE, S, MULTIPLE)
                if status != "pass":
                    first_failure = j
            steps.writerow([j, *costs, error, status, " ".join(str(x) for row in poly for x in row)])
            wave, slope = driver["join"](poly)
            if j % 32 == 0:
                time = 20+j//RATE
                print("316 reached", time, "error times 2^128", error, flush=True)
                if time >= 52:
                    row = capture(time, wave, slope, error, constants, driver["root"])
                    capture_table.writerow(row)
                    print("316 checkpoint", row, flush=True)
                    if row[-1]:
                        signs.add(row[-1])
    print("First failed control step", first_failure, "successful signs", sorted(signs))
    assert len(signs) <= 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
