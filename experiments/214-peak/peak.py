"""Analytical budget and rank checks for the purely imaginary construction."""
import csv
from fractions import Fraction as F
from itertools import combinations
from math import ceil, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
B = F(29, 5)


def load(folder, name, alias=None):
    source = HERE/((alias or name)+".csv")
    if not source.exists():
        source = HERE.parent/folder/(name+".csv")
    with source.open(newline="") as f:
        return list(csv.DictReader(f))


def save(name, fields, rows):
    with (HERE/(name+".csv")).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)


def bounds(items, **condition):
    row, = [r for r in items if all(r[k] == str(v) for k, v in condition.items())]
    return F(row["lower"]), F(row["upper"])


def cost(key, x, y, q, goal):
    # Preserve exact comparison. Where needed, round positive printed numbers upward.
    return key, x, y, F(ceil(q*2**192), 2**192), goal, int(q < goal)


def data():
    node = load("183-slips", "nodes")
    integrals = load("209-curvature", "bounds")
    k = bounds(node, test="curvature")
    v = bounds(node, test="velocity")
    s = bounds(node, test="slope")
    d = bounds(load("196-cap", "constants"), item="d")
    p = bounds(integrals, pieces=8, edges=2, quantity="P")
    controls = load("199-imaginary", "controls", "tangent_controls")
    det = bounds(controls, moving=1, slabs=16)
    slopes = load("199-imaginary", "slopes")
    a, b = (bounds(slopes, freq=j, moving=1, slabs=16, test="B") for j in (0, 4))
    assert det[0] > 0 and v[1] < 0 and s[0] > 0 and p[1] < 0 and d[0] > 0
    assert k[1]-s[1]*p[0]/2 < 0
    yield cost("curvature", 0, 0, -(k[1]-s[1]*p[0]/2)/v[0], 0)
    yield cost("conversion", 0, 0, -p[1]/(2*v[0]), 0)
    x, y = max(map(abs, b))/det[0], max(map(abs, a))/det[0]
    yield cost("half_squared", 0, 0, x*x+F(71, 100)*y*y, F(81, 100))
    yield cost("background_peak", 0, 0, x+y, 2)
    yield cost("matched", 0, 0, (2*p[1]*s[0]-4*k[0])/d[0], F(28, 5))
    yield cost("flattened", 0, 0, s[1]/d[0], F(1, 2))
    yield cost("combined", 0, 0, F(28, 5)+F(1, 32), B)
    yield cost("peak", 0, 0, B+F(1, 16)+2*F(1, 16)**2, 6)
    yield cost("norm", 0, 0, F(91, 100)+F(1, 32)+2*F(1, 64), 1)
    yield cost("symbolic_cutoff", 0, 0, B**2*(F(6, 5)+F(12, 2**28))/2**16, F(1, 32)**2)
    for j in (*range(1, 17), 32, 64):
        rho = F(1, 2**j)
        k = 2**(14+4*j)
        for name, m in [("cutoff", k), ("half_length", k//2), ("slower", 2**(14+2*j))]:
            leading = (B/rho)**2*(F(6, 5)+F(12, m*m))/(4*m)
            yield cost(name, j, m, leading, (rho/32)**2)
    for gamma in (1, 2):
        for p in (F(1, 2), 1, F(3, 2)):
            # Aη = rho^(gamma-p) tends to zero exactly when this passes.
            yield cost("power", gamma, p, p, gamma)


def walks():
    for n in range(7):
        count = 2*n+1
        for indices in combinations(range(count), n):
            yield n, "".join("+" if j in indices else "-" for j in range(count))
    for n in (12, 32):
        yield n, "+"*n+"-"*(n+1)
        yield n, "-"*(n+1)+"+"*n
        yield n, "-+"*n+"-"


def polynomial(x, values):
    # Newton forward differences at consecutive integer nodes.
    out = [F(0)]*len(values)
    factors = [F(1)]
    for start in x:
        for i, c in enumerate(factors):
            out[i] += c*values[0]
        values = [b-a for a, b in zip(values, values[1:])]
        factors = [(a-start*b)/len(factors) for a, b in zip(
            [F(0)]+factors, factors+[F(0)], strict=True)]
    return out


def evaluate(series, t):
    z = y = F(0)
    for c in reversed(series):
        y = t*y+z
        z = t*z+c
    return z, y


def maximum(signs):
    total = high = 0
    for s in signs:
        total += 1 if s == "+" else -1
        high = max(high, total)
    assert total == -1
    return high


def experiment(n, symbols):
    spatial = list(range(-n, n+1))
    # Every factor changing sign at ±j has derivative 1/j there.
    signs = {}
    for j in spatial:
        omit = abs(j)
        slope = F((-1)**n) if j == 0 else prod(
            F(j*j-k*k, j*j+k*k) for k in range(1, n+1) if k != omit)
        assert slope != 0
        signs[j] = "-" if slope > 0 else "+"
    available = spatial.copy()
    ordered = []
    for sign in symbols:
        j = next(k for k in available if signs[k] == sign)
        available.remove(j)
        ordered.append(j)
    coeff = polynomial(spatial, [ordered.index(k)+1 for k in spatial])
    velocity, s, k = F(-3, 8), F(1, 8), F(-1, 2)
    d, q, rho, lam = F(3, 10), 5, F(1, 2**12), F(1, 2**32)
    # Symbolic coefficient of (z,F,L′) in Kz + d(ρH+QF)/4.
    hcoeff = [-4*k/(d*rho), -F(q, rho), lam/rho]
    net = [u+d*rho*v/4 for u, v in zip((k, d*q/4, 0), hcoeff, strict=True)]
    assert net == [0, 0, d*lam/4]
    times, control = {}, {}
    for j in spatial:
        z = F(2*j+1, 2)
        p = z*prod((z*z-i*i)/(z*z+i*i) for i in range(1, n+1))
        derivative = evaluate(coeff, z)[1]
        f = s*(z-lam*p)/d
        h = (-4*k*z/d-q*f+lam*derivative)/rho
        assert k*z+d*(rho*h+q*f)/4 == d*lam*derivative/4
        value = evaluate(coeff, F(j))[0]
        assert value == ordered.index(j)+1
        times[j] = -net[2]*(value-coeff[0])/velocity
        control[j] = times[j]-k*j*j/(2*velocity)
    assert len(set(times.values())) == len(set(control.values())) == 2*n+1
    assert sorted(spatial, key=times.get) == ordered
    assert sorted(spatial, key=lambda j: -times[j]) == ordered[::-1]
    altered = "".join(signs[j] for j in sorted(spatial, key=control.get))
    return (n, symbols, " ".join(map(str, ordered)), " ".join(map(str, coeff)),
            maximum(symbols), int(n > 0), altered, maximum(altered))


def run():
    save("costs", "test power parameter upper target passed", data())
    save("walks", "n word labels polynomial peak reversal_nontrivial no_curvature changed_peak",
         (experiment(n, word) for n, word in walks()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
