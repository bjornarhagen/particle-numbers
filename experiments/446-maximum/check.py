"""Audit each curvature and timing enclosure with independent arithmetic."""
import argparse
import csv
import hashlib
from fractions import Fraction as Q
from pathlib import Path


BASE = Path(__file__).resolve().parent
G, D, U = 1 << 96, 10**24, 10**18
DEN = 64*(5*G)**3
ALPHA, GAP, LOG = Q(46645413, 10**8), Q(17206649, 10**14), Q(277258872, 10**8)


def read(file, names, first, count, sibling=None, digest=None):
    path = BASE/file
    if sibling and not path.exists():
        path = BASE.parent/sibling/file
    if digest:
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    with path.open(encoding="ascii", newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == names.split(",")
        rows = [tuple(int(x) for x in line) for line in table]
    assert [r[0] for r in rows] == list(range(first, first+count))
    assert all(len(r) == names.count(",")+1 for r in rows)
    return rows


def ceiling(value, saved):
    assert saved-1 < value <= saved


def check_curve(lines, data, misses):
    initial = Q(1, 10**17)
    k0 = (G+10**17-1)//10**17
    ceiling(initial*G, k0)
    b0 = GAP*LOG/(32*ALPHA)
    start = max(b0-Q(319611682, 10**16), Q(319611684, 10**16)-b0)
    assert DEN % G == 0
    scale = DEN//G
    force, slope = [], []
    for n, residual, c, a, error, h in lines:
        row = data[n-1]
        e0, e1, e2 = row[3:6]
        cap, y, _, k, fit, transfer, slack = row[9:]
        assert 0 < cap <= 10*G and 0 < y*32 < G and min(e0, e1, e2, fit) >= 0
        f = e0+e1+64*e2
        assert DEN*(residual-1) < D*f <= DEN*residual
        prev = data[n-2][12] if n > 1 else k0
        assert 8*scale*(k-prev-1) < 12*scale*y+f <= 8*scale*(k-prev)
        assert 4*G*(transfer-1) < D*(4*k+y) <= 4*G*transfer
        assert 0 < slack == 99*10**12-fit-transfer
        slope.append(fit+transfer+1000)
        ceiling(D*start+Q(sum(slope), 8), h)
        if n > 32:
            assert c == a == error == 0
            continue
        force.append((12*k+7800*y)*scale + 72*f)
        c_exact = Q(2, 10**15)+Q(sum(force), 8*DEN)
        a_exact = c_exact+Q(4*k+97*y, 8*G)+Q(f, DEN)
        ceiling(D*c_exact, c)
        ceiling(D*a_exact, a)
        assert error == a+136*fit
        for label, valid in (("state", y*10**15 < G), ("characteristics", k*10**13 < G),
                             ("residual", residual < 10**11), ("acceleration", a < 10**14),
                             ("curvature", n < 31 or error < 900*10**12)):
            if not valid:
                misses.append((n, label))


def log_series(x, n):
    # The truncated series for -log(1-x) works for either sign here.
    result = 0
    for j in range(n, 0, -1):
        result = x*(Q(1, j)+result)
    return result


def exponential(x, n):
    value = Q(1)
    for j in range(n, 0, -1):
        value = 1+x*value/j
    return value


def checks():
    assert Q(15, 4)*ALPHA < LOG-1 < Q(31, 8)*ALPHA
    assert 59*ALPHA < LOG*10 < 60*ALPHA
    assert Q(-1, 10) < LOG-1-4*ALPHA and LOG-1-Q(15, 4)*ALPHA < Q(24, 1000)
    assert exponential(ALPHA*15/4, 7) > Q(57, 10)
    assert 4*ALPHA < Q(19, 10)
    assert 2*exponential(Q(19, 10), 21)-exponential(Q(19, 10), 20) < Q(67, 10)
    assert ALPHA*GAP*976*57 > 32*10000*Q(139, 10**10)
    assert ALPHA*GAP*11*67 < 32*100*Q(19, 10**9)
    assert exponential(ALPHA*59/10, 6) > 14
    assert LOG-1-59*ALPHA/10 < Q(-97, 100)
    assert 14*97*GAP > 3200*Q(70101, 10**12)
    for x, n in [(Q(7, 2), 36), (Q(3, 50), 17)]:
        assert 2*(exponential(x, n)-exponential(x, n-1)) < Q(1, 10**15)
    assert 4*GAP*10**6 < 1
    assert 8*192*193*385 < 6*(600*8)**2
    assert 3*65**2 < 13*32**2 and 6*65 < 13*32


def reference(rates):
    l0, l1 = rates[4][1:]
    m0, m1 = rates[5][1:]
    d0, d1 = rates[6][1:]
    r0, r1 = rates[7][1:]
    assert 46*D < 100*l0 <= 100*l1 < 100*m0 <= 100*m1 < 48*D
    assert (d0, d1) == (m0-l1, m1-l0)
    assert r0*l1 <= m0*D < (r0+1)*l1
    assert (r1-1)*l0 < m1*D <= r1*l0
    assert D < r0 <= r1 < 2*D and 0 < d0 <= d1
    basic = 4*log_series(Q(1, 2), 128)
    width = Q(8, 129*2**129)
    times, periods = [], []
    for l, r, d in [(l1, r0, d1), (l0, r1, d0)]:
        times.append((basic*D/l, (basic+width)*D/l))
        periods.append(tuple(-log_series(1-Q(r, D), n)*D/d for n in (8, 9)))
    maxima = []
    for time, shift in zip(times, reversed(periods)):
        maxima.append((time[0]-shift[1], time[1]-shift[0]))
    return maxima, times, periods, [(0, 0), (0, 0)]


def ranges(lines, steps):
    fit, transfer = steps[30][13:15]
    turn = Q(10**9*(fit+transfer), 13*D)
    back = Q(10**8*lines[47][5], 7*D)
    height = Q(lines[31][5], D)
    for x, delta in ((LOG-1, turn), (LOG, back), (1, turn+back)):
        center = x/ALPHA
        yield [(center-delta,)*2, (center+delta,)*2]
    gain = [GAP/(32*ALPHA*exponential(1-LOG, n)) for n in (48, 49)]
    yield [(gain[0]-height, gain[1]-height), (gain[0]+height, gain[1]+height)]


def verify(saved, bounds):
    (left, right), (a, b) = bounds
    lo, hi = saved
    assert lo <= hi
    assert lo <= left*U <= right*U < lo+1
    assert hi-1 < a*U <= b*U <= hi


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verbose = cli.parse_args().details
    checks()
    data = read("steps.csv",
                "n,b,v,e0,e1,e2,j,d2,peak,cap,complete96,finite96,k96,fit24,transfer24,slack24",
                1, 352, "443-equal",
                "327c44efdf2471f1cc93695a8d88f1dee1a65d34a1fbc73e2053215ca3cd454b")
    rates = read("coefficients.csv", "index,low24,high24", 0, 14, "427-drift",
                 "cfa9364289d75090d884ec1eb168531144b18d55011ed706c8fc4cf7dfd28406")
    lines = read("curvature.csv", "n,u24,c24,a24,perturb24,h24", 1, 56)
    windows = read("windows.csv", "index,low,high,model_low,model_high", 0, 4)
    misses = []
    check_curve(lines, data, misses)
    if verbose:
        print("Upper acceleration discrepancies on steps 31 and 32 in 10^-24",
              lines[30][4], lines[31][4])
    for row, real, model in zip(windows, ranges(lines, data), reference(rates)):
        i, low, high, start, end = row
        verify((low, high), real)
        verify((start, end), model)
        if i == 3:
            if low <= 67*10**9 or high >= 69*10**9:
                misses.append("height")
        else:
            error = max(abs(x-y) for x in [low, high] for y in [start, end])
            if verbose:
                print("Row", i, "maximum difference in 10^-18", error)
            if error*[5000, 5000, 2500][i] >= U:
                misses.append((i, "time"))
            if error*100000 >= U:
                misses.append((i, "sharper time"))
    print("446 checked 56 steps and 4 intervals.")
    print("Misses", misses)


if __name__ == "__main__":
    main()
