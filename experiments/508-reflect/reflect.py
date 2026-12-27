"""508. Reflect the marker and use one more retained height."""
import csv
from fractions import Fraction as Q
import importlib.util
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def direct_solver():
    path = HERE.parent/"500-placement"/"placement.py"
    if not path.is_file():
        path = HERE/"source500.py"
    spec = importlib.util.spec_from_file_location("wave500_direct", path)
    assert spec is not None and spec.loader is not None
    solver = importlib.util.module_from_spec(spec)
    previous = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(solver)
    finally:
        sys.dont_write_bytecode = previous
    return solver


s = direct_solver()


PI, R, BETA = s.PI, s.R, s.BETA
GAMMA = PI-BETA
U = R*GAMMA
G = s.fade(U/2)**2
HEIGHT = 10**35


def residue(phase):
    return phase-PI*s.nearest(phase/PI)


def cost(N, b, x):
    K = N/R
    return N*(abs(b-G*(1+x/(2*K)))+G*220010/(K*K))


def generate():
    # Same constants and trim tolerance as 500. Evaluate at U/2, then square.
    s.checks()
    assert s.between(G, 88, 89) and s.between(U, 4854, 4855)
    assert s.above(Q(".464")-(U-s.T)/4)
    assert s.above(BETA*2-Q("2.396"))
    fib = [0, 1]
    while len(fib) < 72:
        fib.append(fib[-1]+fib[-2])
    tests, controls, misses = [], [], []
    for i in (45, 46, 50, 60, 70):
        n, m = fib[i], fib[i-2]
        assert 10**9 < n < 2*10**14 and n+1 < fib[i+1]
        k, j = n/R, n-m+1
        amplitude = BETA/2+Q(".07")/k
        X = [(n+u)*GAMMA-j*PI+(1-2*u)*amplitude for u in (0, 1)]
        assert s.between(X[0], -2543, -2540) and s.between(X[1], -1801, -1799)
        assert all(s.above(x+PI-Q(".59")) for x in X)
        earlier = [s.predicted(n, m, u, 3) for u in (0, 1)]
        for a in (-1, 1):
            pair = s.perturb([(x+y)/2 for x, y in zip(*earlier)], n, a)
            for u in (0, 1):
                assert s.above(Q(".1")-s.cost(n, u, pair, earlier[u]))
            slope, fraction = s.camera(*pair)
            p = slope/R
            low = max(10**7, -s.cell(R*Q(".371")-slope, 1))
            high = s.cell(slope+R*Q(".371"), 1)
            assert (low, high) == (n, n+1)
            first = [residue(PI*fraction-N*BETA) for N in (n, n+1)]
            assert all(s.above(Q(".751")-abs(x)) for x in first)
            for u in (0, 1):
                N = n+u
                for c in (-1, 0, 1):
                    b = G*(1+(X[u]+Q(".075")*c)/(2*(N/R)))
                    price = cost(N, b, X[u])
                    assert s.above(G-b) and s.above(Q(".009")-price)
                    second = [residue(2*p*(b/G-1)-z*GAMMA) for z in (n, n+1)]
                    hits = [n+r for r in (0, 1) if s.above(Q(".945")-abs(second[r]))]
                    answer = hits[0] if len(hits) == 1 else -1
                    if (answer != N or not s.between(abs(second[u]), 523, 677)
                            or not s.above(abs(second[1-u])-Q("1.26"))):
                        misses.append((i, a, u, c))
                    tests.append((i, a, u, c, N, low, high, s.cell(first[u]), s.cell(second[u]),
                                  s.cell(second[1-u]), s.cell(b, HEIGHT), s.cell(price), answer))
            shared = G*(1+(X[0]/k+X[1]/(k+1/R))/4)
            assert s.above(G-shared)
            costs = [cost(n+u, shared, X[u]) for u in (0, 1)]
            assert all(s.above(Q(".045")-v) for v in costs)
            if not all(s.between(v, 40, 42) for v in costs):
                misses.append(("larger error", i, a))
            controls.append((i, a, n, *(s.cell(v, HEIGHT) for v in (*pair, shared)),
                             *map(s.cell, costs)))
    print("508 forecast misses", misses)
    return tests, controls


def write(name, header, data):
    with (HERE/name).open("w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(data)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests, controls = generate()
    write("tests.csv", "i a s c N first last r t other b cost answer", tests)
    write("controls.csv", "i a n h l b cost0 cost1", controls)
    print("508 wrote", len(tests), "tests and", len(controls), "controls")
