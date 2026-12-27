"""Enclose the two dip thresholds and list the reflected stationary profiles."""
import csv
from collections import Counter
from fractions import Fraction as F
from math import ceil, factorial, floor, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
G = 1 << 35
S = 1 << 192
N = 10**9
EPS = F(1, 10**6)
ZERO = F(0)
ONE = F(1)


def root(x):
    j = isqrt(floor(x*S*S))
    return F(j, S), F(j+int(j*j < x*S*S), S)


def atan(x):
    assert 0 <= x <= F(2, 5)
    w = ZERO
    for j in reversed(range(68)):
        w = F(1, 2*j+1)-x*x*w
    lo, hi = w*x, w*x+x**137/137
    a, b = F(floor(S*lo), S), F(ceil(S*hi), S)
    assert (b-a)*2**160 < 1
    return a, b


def pi():
    u, v = atan(F(1, 5))
    a, b = atan(F(1, 239))
    return 16*u-4*b, 16*v-4*a


P, Q = pi()
R, T = root(2)


def phase(m, j, index):
    k = F(index, G)
    x, y = root(2*k*k/(1-3*k*k))
    linear = sorted((16*k-2*m+1)*p for p in (P, Q))
    lo = linear[0]-2*atan(y)[1]-j*EPS
    hi = linear[1]-2*atan(x)[0]-j*EPS
    if hi < 0:
        return -1
    if lo > 0:
        return 1
    raise ArithmeticError("unresolved phase")


def dip(m, j):
    left, right = G//16, G//4
    assert phase(m, j, left) == -1 and phase(m, j, right) == 1
    while right-left > 1:
        h = (left+right)//2
        if phase(m, j, h) > 0:
            right = h
        else:
            left = h
    end = int(j > 0)
    k = F((left, right)[end], G)
    p = (P, Q)[end]
    r = (R, T)[end]
    energy = 4*p*(2*k**2-k**4)+2*r*root(1-3*k*k)[end]/3+j*EPS
    rounded = (floor, ceil)[end]
    return m, j, left, right, rounded(N*r*k), rounded(N*energy)


def costs(kind, m, dips):
    if kind == 0:
        k = F(m, 8)
        lo, hi = root(1-k*k)
        return (floor(N*lo), ceil(N*hi), floor(N*4*P*(2*k*k-k**4)),
                ceil(N*4*Q*(2*k*k-k**4)))
    if kind == 1:
        low, high = dips[abs(m)]
        return low[-2], high[-2], low[-1], high[-1]
    return 0, 0, floor(N*(4*R/3-64*EPS)), ceil(N*(4*T/3+64*EPS))


def allowed(kind, m, sign, bounds, goal, start, dips):
    if kind == 0:
        return 0
    low, high = (row[-1] for row in dips[abs(goal)])
    if bounds == (low, high):
        return int(kind == 1 and m == goal and sign == start)
    if bounds[0] > high:
        return 1
    assert bounds[1] < low
    return 0


def states(dips):
    rows = []
    for kind, modes in enumerate((range(-2, 3), (-2, -1, 1, 2), (0,))):
        for m in modes:
            bounds = costs(kind, m, dips)
            for position in range(1 if kind == 0 else 2):
                for sign in (-1, 1):
                    flags = [allowed(kind, m, sign, bounds[2:], l, 1, dips) for l in (1, 2)]
                    rows.append((kind, m, position, sign, *bounds, *flags))
    return rows


def controls():
    assert (Q-P)*2**150 < 1 and F(314, 100) < P < Q < F(22, 7)
    for x, terms, target in ((F(7, 10), 5, 2), (2, 7, 7), (F(31, 5), 17, 476)):
        assert sum(F(x**i, factorial(i)) for i in range(terms)) > target
    assert 7**8 > 4_000_005
    # Radial and twist exclusions.
    cap = F("2.34")
    assert 1-4*cap/(16*P) > F(".8") > F(".89")**2
    assert F(".89") > F(".94")**2
    assert 4*P*(2*F(3, 8)**2-F(3, 8)**4) > cap
    cost = F(".93")
    assert R*(F(".94")-F(".94")**3/3) > cost
    s, j = F("2.25"), F(".39")
    assert s*F(".89") > 2 and j*j*27 > 4
    assert 4*(cost+(P/2-s)*j) > cap
    assert 3*(cost+(2*P/3-s)*j) > cap
    for q in (1, 2):
        assert cost*q+(3*P-q*s)*(6-q)*F(".89")/16 > cap

    # Period and phase comparison.
    assert 3*root(F(111, 89))[1]/(16-root(F(200, 89))[1]) < F(1, 4)
    assert 1-F(3, 16)-EPS/2 > F(".81")
    assert T*(F(1000, 1024)+7/F(".9")) < 16
    assert 2*T*(F(20, 19)*F("6.2")+F(25, 24)*F("2.1")) < 25 < 8*P
    b, c, d = F(".93"), F(15, 16), F(".9")
    assert c-EPS/2 > b and 4-6/(4*b) > 2
    assert Q*T/(4*c)*(1/root(c)[0]+3/d) < 6
    assert 16*P-Q*T/root(c)[0] > 45
    assert 45*root(b/(b+EPS))[0]/4 > 3*Q
    # Bound all errors as multiples of epsilon.
    assert 16/(2*d) < 9 and (9+Q/(2*root(F(1, 128))[0]))/c < 29
    assert T*root(1+EPS/b)[1]/2 < F(".72")
    assert 1/(2*b) < F(".54") and F(".54")*5*Q < 9
    assert root(F(1, 8))[1]/(2*d**3) < 1
    assert F(".72")*29+1+9 < 32
    assert 9*T < 13 and 4*Q < 13
    assert 2*T/3*(F(1, 2)+1/(4*d)) < 1
    assert 13+13+1 < 32
    assert 16*P-2*T/(d*c) > 45 and 16*P*c > 2*T/d
    # T(B) at the neck.
    assert 4/root(d)[0]+T/root(F(".1"))[0] < 16
    assert 4*Q*root(F(".2"))[1]/d*(1/d-1/F("1.1"))/2 < F(".7")
    assert 2*R*(P/4)*(1-F(10, 45))*F(3, 4) > F("1.2")


def forecasts(rows, dips):
    bad = []
    bounds = {(kind, abs(m)): (a, b, u, v)
              for kind, m, _, _, a, b, u, v, _, _ in rows}
    for m, lo, hi, left, right in ((1, 9, 10, 104, 106), (2, 27, 29, 185, 188)):
        a, b, u, v = bounds[1, m]
        if not lo*N < 100*a < 100*b < hi*N:
            bad.append(("shortest length", m))
        if not left*N < 100*u < 100*v < right*N:
            bad.append(("dip energy", m))
        if b-a >= 3000 or v-u >= 90000:
            bad.append(("dip widths", m))
    for key, low, high in (((0, 1), 38, 40), ((0, 2), 150, 160), ((2, 0), 188, 190)):
        u, v = bounds[key][2:]
        if not low*N < 100*u <= 100*v < high*N:
            bad.append(("energy", key))
    assert bounds[0, 0] == (N, N, 0, 0)
    order = [(0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 0)]
    energies = [bounds[key][2:] for key in order]
    if any(x[1] >= y[0] for x, y in zip(energies, energies[1:])):
        bad.append("level order")
    if not (energies[-1][1] < 2*N):
        bad.append("ceiling")
    freq = Counter(row[6:8] for row in rows)
    if len(freq) != 6 or [freq[e] for e in energies] != [2, 4, 8, 4, 8, 4]:
        bad.append("multiplicities")
    lo, hi = energies[-1]
    u, v = energies[-2]
    if not N < 100*(lo-v) <= 100*(hi-u) < 4*N:
        bad.append("standing wave gap")
    for goal in (-2, -1, 1, 2):
        for start in (-1, 1):
            total = sum(allowed(x[0], x[1], x[3], x[6:8], goal, start, dips) for x in rows)
            if total != (14 if abs(goal) == 1 else 6):
                bad.append(("flags", goal, start))
    return bad


def save(name, columns, rows):
    with (HERE/name).open("w", newline="", encoding="ascii") as output:
        out = csv.writer(output, lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    controls()
    dips = {m: [dip(m, j) for j in (-32, 32)] for m in (1, 2)}
    rows = states(dips)
    misses = forecasts(rows, dips)
    save("dips.csv", "m j lo35 hi35 radius9 energy9", dips[1]+dips[2])
    save("states.csv", "type m position sign rlo9 rhi9 elo9 ehi9 one two", rows)
    print("410 profiles and flags", len(rows), sum(x[-2] for x in rows),
          sum(x[-1] for x in rows))
    print("410 misses", misses)


if __name__ == "__main__":
    main()
