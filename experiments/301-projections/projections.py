"""301. Pass a pair of complex amplitudes through one lap of projections."""
from cmath import exp
import csv
from fractions import Fraction as F
from math import cos, pi, prod, sin, sqrt, tau
from pathlib import Path

HERE = Path(__file__).resolve().parent


def measure(angles, q):
    a, b = sqrt(1-1/q), sqrt(1/q)
    start = b*exp(1j*angles[0])
    x, y = a, start
    for angle in angles[1:]+angles[:1]:
        v = b*exp(1j*angle)
        amplitude = a*x+v.conjugate()*y
        x, y = a*amplitude, v*amplitude

    def power(reference):
        return abs(x+reference*a)**2+abs(y+reference*start)**2
    return complex(power(1)-power(-1), power(-1j)-power(1j))/4


def reading(size, q, eta, n, ripple):
    position = [tau*j/size for j in range(size)]
    angles = [n*t+ripple*sin(3*t)+eta*(-1)**j for j, t in enumerate(position)]
    signal = measure(angles, q)
    reverse = measure(angles[:1]+angles[:0:-1], q)
    assert abs(reverse-signal.conjugate()) < 1e-10
    lifted = [*angles, angles[0]+tau*n]
    direct = prod(1+(exp(1j*(z-y))-1)/q for y, z in zip(lifted, lifted[1:]))
    assert abs(signal-direct) < 1e-10
    w = signal*exp(-1j*tau*n/q)
    margin = w.real*sin(pi/q)-abs(w.imag)*cos(pi/q)
    if abs(margin) <= 1e-10:
        code = "U"
    elif abs(margin-.01) <= 1e-10:
        code = "B"
    elif margin < 0:
        code = "X"
    else:
        code = "S" if margin > .01 else "C"
    p = 1/q
    bound = 2*p*(1-p)*(pi*sqrt((n*n+4.5*ripple)/size)+eta*sqrt(size))**2
    short = all(abs(z-y) < pi for y, z in zip(lifted, lifted[1:]))
    return abs(signal), code, bound+.01 < sin(pi/q), short


def contrast():
    for size in (12, 48, 192, 768, 3072):
        for q in (2, 3, 5):
            flat = measure([(-1)**j/16 for j in range(size)], q)
            assert abs(flat-(1-4*(q-1)*sin(1/16)**2/q**2)**(size//2)) < 1e-10
            for eta in (0, 1/16):
                trials = [reading(size, q, eta, n, ripple)
                          for ripple in (0, 1) for n in (-4, 1, 4, 7, 13)]
                amplitudes, flags, predicted, short = zip(*trials)
                codes = "".join(flags)
                yield (size, q, eta, f"{min(amplitudes):.13f}", f"{max(amplitudes):.13f}",
                       sum(c in "SCB" for c in flags), codes.count("U"), codes.count("S"),
                       codes.count("B"), sum(predicted), sum(short), codes)


def controls():
    for n in range(3, 13):
        m = n//2-1
        roots = [0, -2, F(-1, 2)] if n%2 else [0, -1, -2, -3]
        extra = range(4, 4+(n-len(roots))//2)
        roots += [sign*r for r in extra for sign in (-1, 1)]
        denom = (-F(2, 5) if n%2 else -F(1, 10))*prod(F(-1, r*r+1) for r in extra)
        c2 = [(1-F(2, j))**2 for j in range(3, 3+m)]
        sizes = []
        for root in roots:
            for x in (root-F(1, 8), root+F(1, 8)):
                f0 = denom*prod(x-y for y in roots)
                d0 = (1+x*x)*prod(x*x+v for v in c2)
                sizes.append(abs(f0)/d0)
        j = next((k for k in range(81) if F(1, 2**k) < min(sizes)), None)
        if j is None:
            yield n, m, "", ""
        else:
            new = (1-F(2, m+3))**2
            difference = F(2, 2**j)*(1-new)*prod(abs(v-new) for v in c2)
            yield n, m, j, difference


def save(file, header, rows):
    with (HERE/file).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("contrast.csv", "N q eta min max correct unclear safe boundary sufficient short codes",
         contrast())
    save("controls.csv", "N m j separation", controls())
