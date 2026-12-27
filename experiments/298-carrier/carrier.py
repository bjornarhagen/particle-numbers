"""298. Exact launch derivatives using products of univariate polynomials."""
import csv
from fractions import Fraction as F
from functools import cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
OMEGA, G = F(3, 4), F(9, 2)
PAIRS = ((3, 4), (5, 12), (7, 24), (13, 15), (19, 49))


def mul(*args):
    out = [1]
    for p in args:
        terms = [0]*(len(out)+len(p)-1)
        for i, a in enumerate(out):
            for j, b in enumerate(p):
                terms[i+j] += a*b
        out = terms
    return tuple(out)


def derivative(p):
    return tuple(i*v for i, v in enumerate(p) if i)


@cache
def integrate(polys):
    return sum(F(2*a, i+1) for i, a in enumerate(mul(*polys)) if i%2 == 0)


# A field is a sum of products (coefficient, radial polynomial, height polynomial).
R = (3, 1)
H = mul(*[(1, 0, -1)]*8)
V = mul(R, R, R, R, H)
A = [(F(1, 324), V, H)]
SLOPE = [(F(4, 324), mul(R, R, H), H),
         (F(1, 324), mul(R, R, R, derivative(H)), H)]  # A_r / r
CENTRIFUGAL = [(F(1, 324), mul(R, R, H), H)]
CUBE = [(F(1, 324**3), mul(V, V, V), mul(H, H, H))]


def times(c, v):
    return [(c*a, x, y) for a, x, y in v]


def center(v):
    return sum(a*x[0]*y[0] for a, x, y in v)


def inner(v, w):
    """Volume integral divided by 4π, with both tubes included."""
    return sum(a*b*integrate((R, x, r))*integrate((y, z))
               for a, x, y in v for b, r, z in w)


W0 = [(F(1, 324), derivative(derivative(V)), H),
      (F(1, 324), V, derivative(derivative(H)))]
W0 += SLOPE + times(-1, A) + times(-16, CUBE)
POWER = inner(A, A)
FOUR = inner(A, CUBE)
C = inner(SLOPE, SLOPE)


@cache
def bulk(s):
    w = W0 + times(-s, CENTRIFUGAL)
    aw = inner(A, w)
    energy = (OMEGA**2*POWER-aw)/2 - 4*FOUR
    second = 2*(OMEGA**2*POWER+aw)
    p2_power = 2*G**2*FOUR - 32*(OMEGA**2*FOUR+inner(CUBE, w))
    fourth_base = 8*inner(w, w)+8*OMEGA**2*aw+2*p2_power
    return energy, second, fourth_base, center(w)


def readings(n, p):
    e, h2, base, w = bulk(n*n+p*p)
    h4 = base+32*p*p*C
    a = center(A)
    q1 = 2*p*center(SLOPE)/a
    i2 = 2*(OMEGA**2+w/a)
    i3 = 4*OMEGA*q1
    azimuth = n*a*a/3
    return POWER, e/POWER, h2/POWER, h4/POWER, q1, i2, i3, 3*azimuth/(a*a)


def save(name, columns, rows):
    with (HERE/name).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(columns.split())
        w.writerows(rows)


def main():
    cases = {(i*a, j*b) for n, p in PAIRS for a, b in ((n, p), (p, n))
             for i in (-1, 1) for j in (-1, 1)}
    for sign in (-1, 1):
        cases.add((0, 5*sign))
        cases.update((n*sign, 0) for n in (3, 4, 5))
    data = {case: readings(*case) for case in sorted(cases)}
    save("clouds.csv", "n p H_scaled E_H H2_H H4_H q1_I I2_I I3_I current",
         ((*case, *row) for case, row in data.items()))
    controls = [(a, b, b, a) for a, b in (*PAIRS, (0, 5))]
    controls += [(3, 0, 4, 0), (3, 4, 4, 0)]
    rows = []
    for n, p, m, q in controls:
        x, y = data[n, p], data[m, q]
        rows.append((n, p, m, q, x[2]-y[2], x[3]-y[3]))
    save("controls.csv", "n p other_n other_p delta2 delta4", rows)
    print("298 saved", len(data), "launches and", len(rows), "comparisons")


if __name__ == "__main__":
    main()
