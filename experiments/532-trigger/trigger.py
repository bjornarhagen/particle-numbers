"""532. One false maximum before or after the trigger. Try both timing cases."""
import csv
import sys
from decimal import Decimal as D
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load_529():
    source = HERE.parent/"529-false"/"false.py"
    if not source.is_file():
        source = HERE/"source529.py"
    spec = spec_from_file_location("peak529", source)
    assert spec is not None and spec.loader is not None
    program = module_from_spec(spec)
    previous = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(program)
    finally:
        sys.dont_write_bytecode = previous
    return program


s = load_529()
R, PI, F, H = s.R, s.PI, s.F, s.H
cut, pos, offset = s.cut, s.pos, s.offset


def margins():
    s.margins()
    M, K = D(6324), D(4*10**7)
    a, e = 1/(4*K), D("3.78")/M
    assert 8*PI/(1+a)-2*e > D("25.12")
    assert 13*PI/(1-a)+D("3.144")+e < 44
    assert D("25.12")/2-44**2/(8*K) > D("12.55")
    assert (D("19.98")+1/M)**2*22 < 2916*PI < D("28.32")**2*D("12.55")
    assert PI/(1-a)+e < D("3.144")
    assert 44/M+D("86.4")*PI/(1-a) < 272
    U = D("28.32")
    C = 2916*PI
    assert 4*C+2*C**2/(100000*(1-C/100000**2)) < 40000
    assert 26*U**3+40000 < 700000
    assert 1200*H/D("1.06")**2-4*C > 3000000
    legs = 2*U+3*H/M
    assert H*PI-PI*legs/(4*M*(1-a))-4*e > 9400
    assert D("7.56")*legs+PI*(U+H/M)*(U+2*H/M)*D(".044")/(4*(1-a)**2) < 500


def stride(b):
    return cut(54*(PI/(1-b/F)).sqrt()) if 0 < b < F else None


def infer(i, j, x, dx):
    # V decreases throughout the bounded search interval.
    slope = dx/(j-i)
    d = (i+j-1)*H//2

    def residual(s):
        return x-i*slope+i*j*H*slope/(2*(s+d))-5832*PI/s**2

    lo = max(100000, -cut(-1200/slope))
    hi = cut(2800/slope)
    if hi < lo:
        return None
    while hi-lo > 1:
        s = (hi+lo)//2
        if pos(residual(s)):
            lo = s
        else:
            hi = s
    hits = [s for s in {lo, hi} if pos(700000-abs(residual(s))*s**3)]
    assert len(hits) <= 1
    return hits[0] if hits else None


def count(i, j, x, m):
    dx = x[j]-x[i]
    if dx <= 0 or not m:
        return None
    assert pos(dx-D("1e-5"))
    r = (offset(j, m)-offset(i, m))*PI/dx
    near = cut(r*R+D(".317"))
    valid = []
    for n in range(max(10**8, near-1), near+2):
        gap = abs(r-n/R)
        angle = r*x[i]/PI+D(n % 2)/2
        phase = PI*abs(angle-cut(angle+D(".5")))
        if pos(PI/4+D(".236")-phase-D("1.18")*gap) and pos(D(".4")-gap):
            valid.append((m, n))
    assert len(valid) <= 1
    return valid[0] if valid else None


def decode(b):
    x = [-2*(y/F).ln() if y > 0 else None for y in b]
    given = stride(b[0])
    answers = {}
    for i, j in combinations(range(4), 2):
        if not 0 < b[j] < b[i]:
            answers[i, j] = None
            continue
        m = infer(i, j, x[i], x[j]-x[i]) if i else given
        answers[i, j] = count(i, j, x, m)
    votes = set()
    for i, j in combinations((1, 2, 3), 2):
        hit = answers[0, i]
        if hit and hit == answers[0, j] == answers[i, j]:
            votes.add(hit)

    if 0 < b[3] < b[2] < b[1]:
        A, B = x[2]-x[1], x[3]-x[2]
        if pos(B-A):
            guess = H*(2*A-B)/(B-A)
            # Later triple when the anchor was true at scheduling.
            later = list(combinations((1, 2, 3), 2))
            hit = answers[1, 2]
            if hit and hit == answers[2, 3] == answers[1, 3]:
                if pos(D(".1")-abs(guess-hit[0])):
                    votes.add(hit)
            # Later triple when the anchor was already false.
            if given and pos(D(".1")-abs(guess-given)):
                direct = {count(i, j, x, given) for i, j in later}
                if None not in direct and len(direct) == 1:
                    votes.update(direct)
    assert len(votes) == 1
    return votes.pop()


def trigger(fault):
    # Relative to j. All exact peaks before j are high.
    previous_low = False
    for u in range(-3, 4):
        low = u >= 0
        if (fault, u) in ((1, -1), (4, -2)):
            low = True
        if (fault, u) in ((2, 0), (3, 1)):
            low = False
        if previous_low and low:
            return u
        previous_low = low
    raise AssertionError("no consecutive lows")


def median(reports, fault):
    a, b, c = reports
    if fault == 5:
        a = D(0)
    if fault == 6:
        a = (b*c).sqrt()
    if fault == 7:
        c = (a*b).sqrt()
    if fault == 8:
        c = D(1)
    if fault == 9:
        b = a
    if fault == 10:
        b = c
    altered = [a, b, c]
    choice = sorted(altered)[1]
    return 8+altered.index(choice), choice


def trial(n, case, sign, fault):
    k = n/R
    j = n//2+1-int(case == 4 and n % 2 == 0)
    s.sign_checks(n, case, j+1)
    delay = trigger(fault)
    L = j+delay

    def make(index, i):
        z = PI*(index-D(n)/2)/k
        x = z-s.ripple(case, z)/k+3*sign*(-1)**i/(k*k.sqrt())
        assert pos(x) and pos(4-s.T-z-3/k)
        return F*(-x/2).exp()

    probes = [make(L+p, 0) for p in (8, 9, 10)]
    assert pos(probes[0]-probes[1]) and pos(probes[1]-probes[2])
    probe, anchor = median(probes, fault)
    m = stride(anchor)
    assert pos(m-D("19.98")*k.sqrt()) and pos(D("28.32")*k.sqrt()-m)
    b = [anchor]+[make(L+probe+offset(i, m), i) for i in (1, 2, 3)]
    if fault in (6, 7):
        x = -2*(b[2]/F).ln()
        dx = -2*(b[3]/b[2]).ln()
        residual = x-offset(2, m)*dx/(m+2*H)-5832*PI/m**2
        assert pos(k*abs(residual)-3) and pos(m**3*abs(residual)-700000)
    if fault >= 11:
        b[fault-11] *= (-PI/(2*k)).exp()
    decision = decode(b)
    assert decision == (m, n)
    return n, case, sign, fault, delay, probe, m, *(cut(y*10**30) for y in b), *decision


def tests():
    for n in (10**8, 10**8+1, 10**10, 10**10+1):
        for case in (0, 1, 4):
            for sign in (-1, 1):
                for fault in range(15):
                    yield trial(n, case, sign, fault)


def controls():
    for n in (10**14, 10**16, 10**18, 10**20):
        anchor = F*(-11*PI*R/(2*n)).exp()
        costs = []
        for N in (n, n+2):
            k = N/R
            A = F*(-11*PI/(2*k)).exp()
            cost = (abs(anchor-A)+2*A/k**2)*N*D(N).sqrt()
            assert pos(1-cost)
            costs.append(-cut(-cost*10**9))
        yield n, cut(anchor*10**30), *costs


def save(name, cols, rows):
    with (HERE/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(cols.split())
        out.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    margins()
    examples = list(tests())
    extra = list(controls())
    assert len(examples) == 360 and len(extra) == 4
    save("tests.csv", "n case sign fault delay probe m b0 b1 b2 b3 wait answer", examples)
    save("controls.csv", "n anchor cost0 cost1", extra)
    print("532 no misses, maximum cost in billionths", max(max(r[2:]) for r in extra))
