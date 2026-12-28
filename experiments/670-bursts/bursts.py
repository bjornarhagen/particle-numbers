"""Exact one-bit gains with a hidden, persistent rate."""

import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ARMS = ((2, 75), (0, 75), (2, 200), (5, 150), (10, 300), (0, 500), (0, 0), (500, 500))
STEPS = (0, 1, 16, 128, 256, 512, 1024)
GRID = (F(0), F(1, 256), F(1, 2), F(1))
SCALE = 10**15


def program(env, coin):
    """Compute the effective rate and check the reconstructed four probabilities."""
    s, f, j = env
    x, y, z, w = coin
    if x+y+z+w == 0:
        return (s+f)/2, F(0), F(0)
    c, sigma, tau = 1-2*j, 1-s-f, f-s
    t, d = 1-(x+y+z+w)/2, (y+w-x-z)/10
    k = c*t+(c*d)**2/(1-c*t)
    assert -1 <= k < 1
    effective = (1-sigma-tau*tau*k/(1-sigma*k))/2
    assert 0 <= effective <= F(1, 2)

    # Pooled probabilities from the constant-rate flow equations of 663.
    g, h = (3*x+2*y)/5, (2*x+3*y)/5
    l, m = (3*z+2*w)/5, (2*z+3*w)/5
    if effective == F(1, 2):
        a = b = (g+h)/(g+h+l+m)
    else:
        r = effective/(1-2*effective)
        den = (g+l)*(h+m)+r*(g+l+h+m)
        a = (g*(h+m)+r*(g+h))/den
        b = (h*(g+l)+r*(g+h))/den

    v = (g-h+d*(a+b)+t*(a-b))/2
    diff = tau*v/(1-sigma*k)
    mean = c*d*diff/(1-c*t)
    rates = ((a+mean+diff, b+mean-diff), (a-mean-diff, b-mean+diff))
    for i, hazard in enumerate((s, f)):
        first, second = rates[i]
        assert 0 <= first <= 1 and 0 <= second <= 1
        aa = g+(1-g-l)*((1-j)*first+j*rates[1-i][0])
        bb = h+(1-h-m)*((1-j)*second+j*rates[1-i][1])
        assert first == (1-hazard)*aa+hazard*bb
        assert second == hazard*aa+(1-hazard)*bb
    return effective, a, b


def limit(env, m):
    rate, a, b = program(env, (F(1, m), F(0), F(0), F(1)))
    p = F(1, m)
    predicted = p*(1-27*rate-6*(1-2*rate)*p)
    divisor = 6+13*rate+(13-rate)*p+6*(1-2*rate)*p*p
    assert a-2*b == predicted/divisor
    return (a-2*b)/8


def startup(rates, j, m, gain):
    """True-bit probabilities conditional on each current rate and law."""
    states = tuple(product(range(2), repeat=2))
    matrix = [[(2048-j if r == u else j)*(2000-rates[r] if i == v else rates[r])*(3-v)
               for u, v in states] for r, i in states]
    base = 2048*2000*5*m
    mass = [0]*4
    den, weighted = 1, 0
    for _ in range(128):
        weighted = (weighted+mass[0]-2*mass[1]+mass[2]-2*mass[3])*base
        post = [den+(m-1)*t for t in mass]
        mass = [sum(coef*q for coef, q in zip(row, post)) for row in matrix]
        den *= base
    early = F(weighted, 16*den)
    total = early+gain*(4096-128)
    error = F(3, 5)**128*F(5, 2)
    lo = (total-error)*SCALE//4096
    hi = (total+error)*SCALE//4096
    assert lo == hi
    return early*SCALE//128, lo


def check_programs(env):
    rare = program(env, (F(0), F(0), F(0), F(1)))[0]
    possible = int(27*rare < 1)
    positive = 0
    checked = 0
    for coin in product(GRID, repeat=4):
        _, a, b = program(env, coin)
        checked += 1
        positive += int(a > 2*b)
        if a > 2*b or 1-a > 2*(1-b):
            assert possible
    return rare.numerator, rare.denominator, possible, checked, positive


def main():
    with ((ROOT/"tests.csv").open("w", newline="") as file,
          (ROOT/"controls.csv").open("w", newline="") as detail):
        tests, controls = (csv.writer(f, lineterminator="\n") for f in (file, detail))
        tests.writerow("arm j m num den first128 first4096".split())
        controls.writerow("arm j rareNum rareDen possible checked positive".split())
        for arm, (s, f) in enumerate(ARMS):
            for j in STEPS:
                env = (F(s, 1000), F(f, 1000), F(j, 2048))
                controls.writerow((arm, j, *check_programs(env)))
                for m in (32, 256, 1024):
                    gain = limit(env, m)
                    early = startup((2*s, 2*f), j, m, gain)
                    if j == 1024:
                        avg = F(s+f, 2000)
                        assert gain == limit((avg, avg, F(0)), m)
                        assert early == startup((s+f, s+f), 0, m, gain)
                    tests.writerow((arm, j, m, gain.numerator, gain.denominator, *early))
            print("670 arm", arm, "completed", flush=True)


if __name__ == "__main__":
    main()
