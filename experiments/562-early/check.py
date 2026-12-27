"""562. Challenge the commitment using a separate rational implementation."""

import argparse
import csv
import sys
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from math import floor
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def load():
    source = ROOT.parent/"539-adjacent"/"check.py"
    if not source.is_file():
        source = ROOT/"replay539.py"
    spec = spec_from_file_location("replay539", source)
    assert spec is not None and spec.loader is not None
    lib = module_from_spec(spec)
    old = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(lib)
    finally:
        sys.dont_write_bytecode = old
    return lib


c = load()
R, K, PI, L, T = c.R, c.K, c.PI, c.LAMBDA, c.T
safe, cut = c.safe, c.cut


def margins():
    c.margins()
    B = (T-Q("2.68")+Q("1.5394029")+Q(".1366614"))/4+Q(".110005")
    assert B < Q(".84077")
    assert T-Q(".207") > Q("2.68")
    assert 663300 > 4110*161
    assert Q("4098.5")*486 > 1989900
    delta = Q(".25")/K
    tol = Q("4.84")/(K*2000)
    tiny = Q(".000001")
    one = 1+tiny
    assert Q(".523")/(1-delta)+tol*2 < Q(".524")
    assert 486*PI/(Q("4098.5")*(1-delta))+2*tol < Q(".373")
    assert PI/(1+delta)-Q("9.68")/(80*K) > Q("3.14")
    for u in [0, Q(".524")]:
        a = Q(".001")+(c.series((T+Q(".020002")+u)/4, "exp")**2+Q(1, 10**30))/Q("3.95")
        assert 2*a/(1-a/(K*2000)) < Q("3.65")+Q("2.2")*u
    assert Q(".523")*delta/(1-delta)+PI/(K-Q(".25"))+tol < 2*tiny
    # Pilot. Use the spacing and phase arguments from 543.
    assert Q("9.68")*(1+delta)/(80*Q("3.14")) < Q(".04")
    assert Q(".02")+Q(".373")/4 < Q(".12")
    assert Q("8.84")*(1+delta)/(80*Q("3.14"))+(Q(".12")+tol)/4 < Q(".066")
    phase = Q("4.42")*one/Q("4098.5")+Q(".066")*(Q(".12")+tol)+(Q(".12")+tol)**2/8
    assert phase < Q(".011")
    assert B+Q(".066")*L+Q(".011") < Q(".96") < PI/4+L/5
    assert 3*(4100+2)**2+2 < Q((3*4100+18)**2, 3)
    # Conditional extra test at h>=1.
    assert Q("278.5")**2*(1-Q(".31")/K) > 278**2
    assert 3*161**2 > Q("278.5")**2*(1+Q(".35")/K)
    assert (Q("7.30")+Q("2.2")*Q(".374"))*(1+delta)/(278*Q("3.14")) < Q(".00932")
    assert Q(".25")+Q(".00932") < Q(".26")
    assert L+Q(".373")/2 < Q("1.464")
    assert L/4+(Q(".12")+tol)/8 < Q(".335")
    assert Q(1, 32)+Q("1.464")*Q(17, 1536) < Q(".048")
    cost = B+Q("3.65")*one/Q("4098.5")+Q(".00932")*Q("1.464")
    assert cost+tiny < Q(".8554")
    # Extrapolated speed. Work with inverse rates first.
    q_gap = (1+Q(".29")/K)*(Q(".54")/(663300*(1-Q(".29")/K)**2)+Q("7.56")/(PI*161))
    assert q_gap < Q(".016")
    assert (K+Q(".29"))/(1-q_gap/K) < K+Q(".31")
    assert (1+Q(".35")/K)**2/(1-Q(".29")/K)**3 < one
    assert Q(".523")*Q(".35")/(K-Q(".35")) < tiny/10
    assert one*(Q("14.60")+Q("4.4")*Q(".524")) < Q("14.601")+Q("4.4")*Q(".524")
    assert one*(Q(".524")/16+Q(".54")/663300) < Q(".524")/16+2*tiny
    # Piecewise extremal analysis in U. Use rational lower bounds
    # for the square-root denominators at each endpoint.
    assert 459**2*PI < 663300
    assert 3*Q("14.601") > Q("4.4")*Q(".374")
    for u, v in [(Q(0), 161), (Q(".123"), Q("160.9")),
                 (Q(".24"), 224), (Q(".374"), 280)]:
        if u:
            assert v*v < 459**2*u
        risk = Q(".125")*u/2+2*tiny+(Q("14.601")+Q("4.4")*u)/(Q("3.14")*v)
        assert risk < Q(".042")
        if u >= Q(".24"):
            risk = Q(".042")
        peak = Q(".8554")+Q(".048")*u**2+Q(".335")*max(0, Q(".12")-u/2)
        target = PI/4+L/5-Q(".006")
        shift = max(0, u/2-Q(".12"))
        assert peak+3*risk*(L+Q(".12")+shift)+10*tiny < target+Q(".45")*shift
    assert Q(".26")+3*Q(".042") < Q(".387") < Q(".40")
    assert Q("3.15")/K < tiny
    assert 3*Q(".60")*PI/(K-Q(".25"))+3*Q("7.56")*one/2000 < Q(".01135")
    assert PI/2+Q(".4")*(L+Q(".208")) < PI


def limits(h):
    return ((1370*3**h-12)**2 if h else 1998**2, (4110*3**h-8)**2)


def candidates(x, r, h=None, D=None):
    if h is None:
        w, cap = Q(".31"), Q(".96")
    else:
        lower, upper = limits(h)
        if not (safe(r-lower) and safe(upper-r)):
            return
        if h and safe(D-Q(".373")):
            return
        w, cap = (Q(".31"), Q(".925")) if h else (Q(".35"), Q(".99"))
    center = floor(R*r)
    for n in range(max(10**7, center-1), center+3):
        error = r-n/R
        if not safe(w-abs(error)):
            continue
        angle = r*x+PI*n/2
        j = floor(angle/PI)
        for i in (j, j+1):
            residual = angle-i*PI
            if not safe(cap-L*abs(error)-abs(residual)):
                continue
            if h and safe(4*c.wait(h)**2-557**2*r):
                if not safe(Q(".26")-abs(error)):
                    continue
                d = max(Q(0), x+D/2)
                limit = Q(".8554")+Q(".048")*D**2+Q(".1675")*max(0, Q(".24")-D)
                if not safe(limit-d/4-abs(residual-(L+d)*error)):
                    continue
            yield n, i


def reader(x, gap):
    h, rate = 0, PI*663300/gap
    hits = []
    while safe(rate-limits(h)[0]):
        hits.extend((h, n, i) for n, i in candidates(x, rate, h, gap))
        h += 1
        rate *= 3
    assert 1 <= len(hits) <= 2
    high = hits[-1]
    answer = high if high[1] % 2 == high[2] % 2 else hits[0]
    return hits, answer


def danger(x, rate, gap):
    base = floor(R*rate)
    slope = L+max(0, x+gap/2)
    for n in range(max(10**7, base-1), base+3):
        offset = n/R-rate
        if not safe(Q(".387")-abs(offset)):
            continue
        y = PI*n/2+x*rate+offset*slope
        # Search just the sublattice of index parity equal to n.
        left = 2*floor((y/PI-(n & 1))/2)+(n & 1)
        for j in (left, left+2):
            if safe(PI/4+slope/5-Q(".006")-abs(y-PI*j)):
                return True
    return False


def report(n, case, index, sign):
    data = c.peak(n, index, case)
    b = data[0]+Q(99*sign, 100)*c.budget(n)
    c.feasible(data, b, c.budget(n))
    x = -2*c.log(b/c.F)
    if sign == 0:
        exact = PI*R*(index-Q(n, 2))/n
        assert abs(x-exact) < c.TOL
        x = exact
    return b, x


def prefix(n, case, H, s0, s1, pilot):
    initial = (report(n, case, H, s0), report(n, case, H+1, s1))
    x, y = (item[1] for item in initial)
    assert safe(x+Q(".12")) and safe(Q(".019998")-x) and safe(Q(".02")-y)
    j = 0
    while safe(PI-(y-x)*(4110*3**j-10)**2):
        j += 1
    m = c.wait(j)
    length = m//2
    assert m == 2*length
    _, z = report(n, case, H+length, pilot)
    q = PI*length/(z-x)
    gap = 2*(z-x)+(z-x)/length-(y-x)
    rate = PI*m/gap
    assert abs(rate-n/R) < Q(".31") and abs(q-n/R) < Q(".29")
    if j and safe(3*limits(j-1)[1]+1-q):
        assert list(candidates(x, q)) == [(n, H)]
        branch, chosen = 1, int(H % 2 != n % 2)
    else:
        branch, chosen = 2, int(danger(x, 3*rate, gap))
    return (j, m, length, branch, chosen), initial, rate


def response(n, case, H, saved, end):
    (j, m, length, branch, chosen), initial, rate = saved
    out = []
    for offset, (b, x) in enumerate(initial):
        far, y = report(n, case, H+m+offset, end)
        if PI*m*R/n <= Q(".374"):
            assert safe(Q(".042")-abs(rate-PI*m/(y-x)))
        valid, answer = reader(x, y-x)
        assert (j, n, H+offset) in valid
        if branch == 1:
            assert valid[-1][0] == j
        else:
            assert valid[0][0] == j
        out.append((cut(b*10**30), cut(far*10**30), len(valid), *answer))
    assert out[chosen][-3:] == (j, n, H+chosen)
    return out


def tests():
    for n in (10000000, 10000001, 35000001, 42025000, 42025001,
              379456000, 379456001, 102334155):
        for case, a in product(range(5), (-119, -60, 0, 19)):
            H = n//2 if not a else cut(Q(n+1, 2)+n*Q(a, 2500)/PI)
            for s0, s1, pilot in product((-1, 1), repeat=3):
                saved = prefix(n, case, H, s0, s1, pilot)
                data = saved[0]
                if n in (42025000, 379456000) and s0 == -s1:
                    assert data[0] == int(n == 379456000)+int(s0 < 0)
                for end in (-1, 1):
                    values = response(n, case, H, saved, end)
                    yield (n, case, a, s0, s1, pilot, end, H, *data, *values[data[-1]])


def controls():
    for g, a in product((0, 1, 2, 5, 10), (0, 1)):
        forced = []
        for higher in (0, 1):
            n = 33165000*3**(2*g+higher)
            H = n//2+3**higher*a
            saved = prefix(n, 0, H, 0, 0, 0)
            j, m, length, branch, i = saved[0]
            assert (j, i) == (g+higher, a if higher else 1-a)
            data = response(n, 0, H, saved, 0)
            assert data[0][2:4] == (2, g+1-a)
            forced.append((Q(H-n//2, n), Q(m, n), *data[0]))
            yield (g, a, n, H, *saved[0], *data[i])
        assert forced[0] == forced[1]


def verify(name, header, rows, size, verbose):
    with (ROOT/name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == header.split()
        actual = [tuple(map(int, row)) for row in reader]
    assert len(actual) == len(rows) == size
    for seen, truth in zip(actual, rows):
        assert seen == truth, (seen, truth)
        if verbose:
            print(name, *seen)
    print("562 verified", name, len(rows), "rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    tail = "H j m L branch i b far labels decoded count index"
    verify("tests.csv", "n case a s0 s1 pilot end "+tail, list(tests()), 2560, args.details)
    verify("controls.csv", "g a n "+tail, list(controls()), 20, args.details)
