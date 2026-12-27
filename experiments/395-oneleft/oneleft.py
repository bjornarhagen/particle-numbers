"""Test time-step error bounds and the final winding in the opposed two-dip launch."""
import csv
from fractions import Fraction as F
from math import isqrt, lcm
from pathlib import Path

import series


HERE = Path(__file__).resolve().parent
M, P, GRID = 192, 18, 2**96
S = 5*GRID
LCM = lcm(*range(1, P+1))
GROWTH = (F(4, 3), F(9, 8), F(6, 5), F(4, 3))


def constants():
    mu = F(7, 4)
    for level, cap in enumerate((F(13, 8), F(7, 4), F(2)), 1):
        potential = max(F(33, 8), 3*(cap+F(1, 256))**2-F(33, 8))
        x = (potential/(2*mu)-F(1, 4))/8
        assert 0 < x < 1
        assert 1+x+x*x/(2*(1-x)) < GROWTH[level]
    assert (1+1/(4*mu))**2/2 + F(1, 2) + (5/mu)**2/4 < 4
    t = F(95, 100)
    assert F(14142, 10000)*(t-t**3/3) > F(939, 1000)
    assert 1+(1-F(13, 40)**2)/2+F(3, 8)*(1-F(13, 40)**2)**2 > F(17, 10)
    series.check_packing()


def ceil_root(value):
    n = isqrt(value)
    return n+(n*n < value)


def residual(w, cubic):
    body, tail, mean = 0, 0, 0
    for a, row in enumerate(w):
        coeff = [x*64 for x in cubic[a]] if a < P-1 else [0]*(6*M+1)
        for index, m in enumerate(range(-M, M+1)):
            linear = (m*m-64)*row[index]
            if a < P:
                linear += 256*(a+1)*w[a+1][index]
            if a < P-1:
                linear += 4096*(a+1)*(a+2)*w[a+2][index]
            coeff[m+3*M] += S*S*linear
        if a < P-1:
            body += sum(map(abs, coeff))
            mean += ceil_root(sum(v*v for v in coeff))*(LCM//(a+1))
        else:
            tail += sum(map(abs, coeff))
    norms = [sum(map(abs, row)) for row in w]
    low = sum(norms[i]*norms[j]*norms[k]
              for i in range(P-1) for j in range(P-1-i) for k in range(P-1-i-j))
    return body, tail, sum(norms)**3-low, mean, sum(norms[1:])


def radius(b, v):
    for index, numerator in enumerate((13, 14, 16), 1):
        spare = numerator*S-8*v
        if spare >= 0 and spare**2 >= 64*b:
            return index
    return 0


def advance(previous, cost, divisor, factor):
    # The integrated forcing contribution to (2) is cost/(divisor * 64 S^3).
    den = 64*S**3*divisor
    num = (previous*den+GRID*cost)*factor.numerator
    den *= factor.denominator
    return -(-num//den)


def ledger(n, w, cubic, density, coarse, refined):
    assert len(w) == P+1 and all(len(row) == 2*M+1 for row in w)
    assert all(abs(x) <= 2*S for row in w for x in row)
    assert len(cubic) == P-1 and all(len(row) == 6*M+1 for row in cubic)
    assert len(density) == 4*M+1
    b = sum(map(abs, density))
    e0, e1, e2, j, v = residual(w, cubic)
    cap = radius(b, v)
    coarse = advance(coarse, e0+e1+64*e2, 1, GROWTH[1])
    small = j+(e1+64*e2)*(LCM//P)
    refined = advance(refined, small, LCM, GROWTH[cap])
    return n, b, v, e0, e1, e2, j, cap, coarse, refined


def terminal(a, velocity):
    values = dict(zip(range(-M, M+1), a))
    margin = -values[1]-sum(abs(values.get(1+m, 0)+values.get(1-m, 0))
                            for m in range(1, M+2))
    corr = series.decode(series.encode(a)*series.encode(a[::-1]), 4*M+1)
    corr[2*M] -= S*S
    norm = sum(m*m*values[m]**2 for m in values)+64*sum(x*x for x in velocity)
    energy = F(352, 7)*(F(norm, 128*S*S)+F(sum(x*x for x in corr), 4*S**4))
    return margin, energy


def outcome(n, field, velocity, y, misses):
    print("step", n, "error in 2^-96", y, flush=True)
    if n == 48:
        first = sum(field)
        second = sum(field[::2])-sum(field[1::2])
        print("center values over S", first, second, flush=True)
        if first*64 >= -S:
            misses.append("first center")
        if second*64 <= S:
            misses.append("second center")
        if y is None:
            misses.append("center signs unresolved")
        return
    margin, energy = terminal(field, velocity)
    print("final separation over S", margin, "reference energy bound", energy)
    if margin*32 <= S:
        misses.append("final winding test")
    if y is None:
        misses.append("final state unresolved")
        return
    if 1000*y >= GRID:
        misses.append("final error")
    bound = F(y, GRID)
    for target in (F(939, 1000), F(4, 5)):
        gap = target-energy-4*bound**2
        if gap <= 0 or gap**2 <= 16*energy*bound**2:
            misses.append(("energy", target))


def save(name, fields, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    field, speed = series.launch()
    steps, endpoints, misses = [], [], []
    coarse = refined = 0
    valid_coarse = valid_refined = True
    for n, (w, cubic, density) in enumerate(series.steps(), 1):
        assert w[0] == field and w[1] == speed
        step = ledger(n, w, cubic, density, coarse, refined)
        steps.append(step)
        cap, coarse, refined = step[-3:]
        if cap != 1 or 256*coarse >= GRID:
            if valid_coarse:
                misses.append(("first coarse failure", n))
            valid_coarse = False
        if not cap or 256*refined >= GRID:
            if valid_refined:
                misses.append(("first refined failure", n))
            valid_refined = False
        field = list(map(sum, zip(*w)))
        speed = [sum(a*x for a, x in enumerate(col)) for col in zip(*w)]
        if n in (48, 160):
            velocity = [8*v for v in speed]
            endpoints.extend((n, m, field[m+M], velocity[m+M]) for m in range(-M, M+1))
            bounds = ([coarse] if valid_coarse else [])+([refined] if valid_refined else [])
            outcome(n, field, velocity, min(bounds, default=None), misses)
        if n % 20 == 0:
            print("395 proposed", n, "of 160 steps", flush=True)
    assert len(steps) == 160 and len(endpoints) == 770
    save("steps.csv", "n b v e0 e1 e2 j cap coarse96 refined96", steps)
    save("endpoint.csv", "n m field velocity", endpoints)
    print("395 misses", misses)


if __name__ == "__main__":
    main()
