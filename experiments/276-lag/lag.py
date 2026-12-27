"""Count and approximate every compatible state on the dominant-site ring."""
import csv
from collections import Counter
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
C, H, B, Q = 425, 2**48, 1024, 2**80
ERR = 1 << 40


def constants():
    d = F(1, B)
    bound = F(1, 75)
    assert (1+d)**2/128 < bound and (1+d)*(5+d)/384 < bound
    assert 5+d < 128 and 3*d+bound < F(1, 60)
    assert 2*d+2*bound < F(3, 100)
    assert F(3, 2)**2 > 2 and 6**2 > 34
    assert F(3, 5)+(3+F(1, 50))/100 < F(5, 6)
    assert F(4, 5)+(12+F(1, 50))/500 < F(5, 6)
    assert (F(6, 5)+F(1, 50))/2 < F(5, 6)
    assert 1-F(5, 6)**2 > F(1, 2)**2
    assert F(3, 5)**2 < F(1, 2) and F(3, 5)-F(12, 29) > F(18, 100) > F(2, 30)
    r = F(1, ERR)
    assert 6+2*d+(2+r)*bound+4 < 15
    assert F(1, 60)+15*r < F(1, 50)
    assert r+30*r/F(94, 100) < F(1, 2**34)


def distance(p):
    x, y = p
    return x*x+y*y


def polarity(lag, pattern):
    return 1-2*(((pattern >> (lag-1)) & 1) ^ (1-lag % 2))


def center(n, pattern):
    z = [(C, 0)]*n
    if n == 3:
        # The reflection in q₁ has multiplier (-416 - 87i)/425.
        z[1:] = [(180, 385), (-87, -416)] if pattern else [(-255, 340), (0, -C)]
    else:
        for j in range(1, n//2+1):
            x, y = (-255, 340) if j % 2 else (0, -C)
            if (pattern >> (j-1)) & 1:
                z[n-j] = (x, -y)
            else:
                z[j] = (x, y)
    assert all(distance(p) == C*C for p in z)
    return z


def predicted(n, pattern):
    if n == 3:
        return 1-pattern
    return sum((-1)**k for k in range(n//2-1)
               if ((pattern >> k) & 3) in (0, 3))


def winding(z):
    count = 0
    for (x, y), (a, b) in zip(z, z[1:]+z[:1]):
        left, right = 8*y-x, 8*b-a
        assert left and right
        if left*right < 0:
            cross = x*b-y*a
            assert cross
            if right*cross > 0:
                count += 1 if right > 0 else -1
    return count


def q5(n, j):
    if n == 3:
        return -3, 29
    if 2*j == n:
        return (-6 if j % 2 else 0), 0
    return (2, 4) if j % 2 else (5, -5)


def beta(n):
    return 5 if n == 3 else 1


def targets(n, t):
    # r in units 1/B, p in units 1/(5B).
    weights = [0]+[B*(5 if (n, j) == (3, 2) else 1)+(-1)**j*t for j in range(1, n)]
    goals = [(0, 0)]*n
    for j in range(1, n//2+1):
        x, y = q5(n, j)
        dx, dy = (5, 0) if j*2 == n else (3, 4)
        a, b = x*B+t*dx, y*B+t*dy
        goals[j], goals[n-j] = (a, b), (a, -b)
    return weights, goals


def next_inputs(z, scale, n, weights, goals):
    unit = 128*n*B*B*scale*scale
    den = 5*unit
    for j in range(1, n//2+1):
        real = imag = 0
        for k in range(1, n):
            t = (k+j) % n
            if not t:
                continue
            x, y = z[k]
            u, v = z[t]
            factor = weights[k]*weights[t]
            real += (x*u+y*v)*factor
            imag += (x*v-y*u)*factor
        a = (weights[j]-B)*(unit//(B*scale))
        b = (weights[n-j]-B*beta(n))*(unit//(B*scale))
        real += a*z[j][0]+b*z[n-j][0]
        imag += a*z[j][1]-b*z[n-j][1]
        x = goals[j][0]*(unit//B)-5*real
        y = goals[j][1]*(unit//B)-5*imag
        u, v = q5(n, j)
        assert 2500*distance((x-u*unit, y-v*unit)) <= den*den
        yield j, x, y, den


def nearest(num, den):
    return (2*H*num+den)//(2*den)


def iterate(n, pattern, weights, goals, origin):
    z, scale = origin, C
    for _ in range(12):
        out = [(H, 0)]+[None]*(n-1)
        for j, x, y, den in next_inputs(z, scale, n, weights, goals):
            side = polarity(j, pattern)
            if j*2 == n:
                det = 4*den*den-x*x
                assert not y and det > 0
                height = isqrt(det*Q*Q)//den
                out[j] = (nearest(x, 2*den), nearest(side*height, 2*Q))
                continue
            k = beta(n)
            squared = x*x+y*y
            base = squared+(1-k*k)*den**2
            det = 4*squared*den**2-base**2
            assert det > 0
            # Project along s and along i*s. Floor the square root
            # in the original L before rounding either coordinate.
            height = side*(isqrt(det*Q**2)//(den**2))*den**2
            u, v = x*base*Q-y*height, y*base*Q+x*height
            unit = 2*squared*Q
            out[j] = (nearest(u, unit*den), nearest(v, unit*den))
            out[-j] = (nearest(x*unit-u, k*unit*den), nearest(v-y*unit, k*unit*den))
        assert None not in out
        z, scale = out, H
    return z


def discrepancies(n, weights, goals, z, scale):
    # The physical candidate is ring/(128 n B scale). Include lag zero.
    ring = [(128*n*B*scale, 0)]+[(weights[i]*x, weights[i]*y)
                                for i, (x, y) in enumerate(z) if i]
    den = 128*n*(B*scale)**2
    total = ((128*n*B)**2+sum(v*v for v in weights))*scale**2
    for j in range(n):
        a, b = goals[j]
        x, y = -a*(den//B), -b*(den//B)
        if j == 0:
            x -= 5*total
        for (u, v), (r, s) in zip(ring, ring[j:]+ring[:j]):
            x += 5*(u*r+v*s)
            y += 5*(u*s-v*r)
        yield F(x*x+y*y, (5*den)**2)


def choice(n, t, label, initial):
    weights, goals = targets(n, t)
    z = iterate(n, label, weights, goals, initial)
    peak = max(discrepancies(n, weights, goals, z, H))
    turns = winding(z)
    near = max((a*C-x*H)**2+(b*C-y*H)**2 for (a, b), (x, y) in zip(z, initial))
    exact = all((H-H//ERR)**2 < distance(p) < (H+H//ERR)**2 for p in z)
    for j in range(1, n//2+1):
        x, y = z[j]
        u, v = z[-j]
        area = y if j*2 == n else x*v+y*u
        exact &= area*polarity(j, label) > 0
    passed = (exact and 400*near < (C*H)**2 and turns == predicted(n, label)
              and peak*ERR**2 < 16)
    coords = " ".join(str(v) for pair in z for v in pair)
    return n, t, label, turns, F(near, (C*H)**2), peak, coords, int(passed)


def save(name, fields, rows):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)


def run():
    constants()
    controls, cases = [], []

    def record(key, n, values, success):
        controls.append((key, n, " ".join(map(str, values)), int(success)))

    for n in range(2, 25):
        m = n//2
        counts = Counter()
        level = 4*C*C
        match = True
        for k in range(1 << m):
            initial = center(n, k)
            for j in range(1, m+1):
                x, y = initial[j]
                u, v = initial[-j]
                observed = x+beta(n)*u, y-beta(n)*v
                assert observed == tuple(w*(C//5) for w in q5(n, j))
            gap = min((x+u)**2+(y+v)**2 for (x, y), (u, v)
                      in zip(initial, initial[1:]+initial[:1]))
            level = min(level, gap)
            turns = winding(initial)
            counts[turns] += 1
            match &= turns == predicted(n, k)
            if n <= 13 or n == 17:
                for t in (-1, 0, 1):
                    cases.append(choice(n, t, k, initial))
        offset = (m-1)//2
        expected = {i-offset: 2*comb(m-1, i) for i in range(m)}
        if n == 3:
            expected = {0: 1, 1: 1}
        record("center", n, [F(level, C*C), min(counts), *(counts[i] for i in sorted(counts))],
               match and counts == expected and level*100 > C*C)
        if n == 3:
            weights, goals = targets(n, 0)
            values = [list(discrepancies(n, weights, goals, center(n, k), C))[1]
                      for k in (0, 1)]
            record("ignored", n, values, min(values) > F(1, 10000))
        elif n >= 4:
            eps = F(1, 128*n)
            lower = 1+(n-1)*eps**2-2*eps*F(9, 4)
            bound = 2+eps*(n-2)
            record("impossible", n, [lower, bound], lower > 0 and bound < F(9, 4))

    save("cases", "n t label winding near2 error2 directions passed", cases)
    save("controls", "name n values passed", controls)
    print("276 cases", len(cases), "largest squared error", float(max(r[5] for r in cases)),
          "misses", [r[:3] for r in controls+cases if not r[-1]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
