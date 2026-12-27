"""295. Sharp overlap envelopes and equal-grid interference experiments."""
from cmath import exp
import csv
from decimal import Decimal as D, localcontext
from math import fsum, sin, sqrt, tau
from pathlib import Path

HERE = Path(__file__).resolve().parent
BUDGETS = tuple(map(D, ("0.50", "0.90", "0.95", "1.00", "1.05")))


def elliptic(s):
    """Return 2K/π and 2E/π at modulus sqrt(s) via DLMF 19.8.5–6."""
    a, g = D(1), (1-s).sqrt()
    ratio = 1-s/2
    for j in range(12):
        ratio -= 2**j*((a-g)/2)**2
        a, g = (a+g)/2, (a*g).sqrt()
    return 1/a, ratio/a


def solve(b, d):
    left, right = D(0), D(1)
    for _ in range(80):
        s = (left+right)/2
        k, e = elliptic(s)
        budget2 = 4*k*(e-(1-s)*k) if d == 0 else d*d*(k*e-1)
        if budget2 < b*b:
            left = s
        else:
            right = s
    overlap = 2*e/k-1 if d == 0 else 2*(1-e/k)/s-1
    return s, overlap


def limits():
    left, right = D(0), D("1.05")
    for _ in range(40):
        b = (left+right)/2
        if solve(b, 0)[1] > solve(b, 1)[1]:
            left = b
        else:
            right = b
    step = D("1e-8")
    center = b.quantize(step)
    for b in (*BUDGETS, center-step, center+step):
        row = [str(b)]
        for d in range(3):
            s, overlap = solve(b, d)
            row.extend([f"{s:.18f}", f"{overlap:.12f}"])
        yield row


def measure(angles, phase_pair):
    """Recover the complex mean using two integrated intensities."""
    pairs = [phase_pair(t) for t in angles]
    def component(offset):
        total = fsum(abs(f+offset*h)**2 for f, h in pairs)
        return total/(2*len(pairs))-1
    return abs(complex(component(1), component(1j)))


def examples():
    for count in (16, 128):
        grid = [tau*j/count for j in range(count)]
        alias = measure(grid, lambda t: (exp(1j*count*t), 1))
        triangle = measure(grid, lambda t: (exp(2j*min(t, tau-t)), 1))
        assert abs(alias-1) < 1e-12 and triangle < 1e-12
        for b in BUDGETS:
            def w(t):
                return sqrt(2)*float(b)*sin(t)
            for d in range(3):
                def pair(t, p=0, q=0):
                    return (exp(1j*((d-7)*t+w(t)/2+p)), exp(1j*(-7*t-w(t)/2+q)))

                def triple(t):
                    a = exp(1j*(3*t+w(t)/3))
                    b2 = exp(1j*(-7*t+w(t)/3))
                    c = exp(1j*((-4-d)*t-w(t)/3))
                    return a*b2, c

                observed = (measure(grid, pair), measure(grid, lambda t: pair(t, 1, -2)),
                            measure(grid, triple))
                yield [b, count, d, *(f"{v:.15f}" for v in observed)]


def save(name, columns, rows):
    with (HERE/name).open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    with localcontext() as ctx:
        ctx.prec = 42
        save("limits.csv", "b s0 L s1 R s2 R_half", limits())
    save("examples.csv", "b samples difference pair rotated product", examples())
