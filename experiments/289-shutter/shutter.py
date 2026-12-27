"""289. Dyadic times and explicit constants for one early image."""
import csv
from fractions import Fraction as F
from itertools import count
from pathlib import Path

HERE = Path(__file__).resolve().parent


def accepts(d, c, j, annulus):
    t = F(1, 2**j)
    scale = 4**d if annulus else 1
    lam = F(1, 2**((16 if annulus else 4)*d))
    return 4*t <= 1 and 8*scale*t <= 1 and c*t*t*scale**2 < lam


def bounds():
    for d in range(1, 13):
        D = F(d*(d+1)*(2*d+1), 288)
        C = 39+3*D
        exponents = []
        ok = 2*C == 48+6*(5+D)
        for annulus in (True, False):
            j = next(j for j in count() if accepts(d, C, j, annulus))
            exponents.append(j)
            ok &= not accepts(d, C, j-1, annulus)
        a, b = 1, 4
        for j in range(4*d):
            a, b = b, 8*b-a
            # cos(2d theta_j - d theta) in the cosine/sine basis.
            unit = ((1, 0), (0, 1), (-1, 0), (0, -1))
            ok &= unit[(2*j+1) % 4] == (0, (-1)**j)
        ok &= 0 < a <= 8**(4*d)
        yield d, D, C, *exponents, a, int(ok)


def controls():
    yield "force", F(1, 16)+1+3*2**2 < 14 and 6*2 == 12
    gain = F(7, 16)
    yield "gain", gain < F(1, 2) and 4/(1-gain) < 8
    yield "variations", F(28, 6) < 5 and F(16, 15) < 2
    C = 39+3*F(30, 288)
    yield "uniform", accepts(2, C, 24, True)
    yield "spaced", accepts(2, C, 9, False)
    b, w = F("1.1723"), F(".05")
    yield "membership", 164969131086693 <= b*2**47 <= 165003759260517
    z = F("-.95")
    yield "arcs", -1 < z < -1/b < 0
    yield "lobes", (1-z*z)*(2+2*b*z)**2 > F(".07")**2
    yield "margin", w*w > F(".0024") == F(".07")**2-w*w
    yield "error", C < 40 and (2+b+w)**2 < 11 and F(440, 512**2) < F(".0024")
    pi = F(22, 7)
    yield "gap", 2+2*b < 5 and 2*F(".02")/5 == F(".008") > pi/512
    K = 50*512**4
    rho = F(1, 2**56)
    yield "inverse", K < 2**42
    yield "shift", K*440*rho**2 < rho/2
    yield "derivative", K*(2*rho+640*rho**2) < F(1, 2)
    yield "launch", 2+b+rho < 4 and w+rho < F(".06")
    yield "small_energy", 4*pi*F(".06")**2 < F(".939")
    eps = F(1, 2**14)
    yield "sup", F(1, 16)+2*pi < 9 and 3+3*eps < F("3.1")
    A = 17+F(1, 16)
    yield "growth", 3*F("3.1")**2 < 2*A and A/8-F(1, 4) < 2
    yield "bootstrap", 3**26*rho < eps
    yield "transfer", 1+F(1, 256)+F("6.1")**2/32 < 4
    yield "energy_gap", 16*pi*eps**2 < F(".001")**2
    yield "barrier", F(".905") < F(".952")**2 and F(".953")**2 < F(".939")


def save(name, header, rows):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)
    print("289", name, len(rows), "misses", [row for row in rows if not row[-1]])


if __name__ == "__main__":
    save("bounds", "d D C uniform spaced cheb passed", list(bounds()))
    save("controls", "name passed", [(name, int(ok)) for name, ok in controls()])
