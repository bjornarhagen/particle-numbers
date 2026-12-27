"""500. Compute both heights and use the first spacing to limit candidates."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


U = 10**128
PAD = Q(1, 10**60)
R = Q(5, 2)


def trim(x):
    return Q((x*U)//1, U)


def machin():
    def atan(q):
        low = sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(120))
        return low, low+Q(1, 241*q**241)
    a, b = atan(5)
    c, d = atan(239)
    assert trim(16*a-4*d) == trim(16*b-4*c)
    return trim(16*a-4*d)


def sine(x):
    assert abs(x) < 4
    y, v = trim(x*x), Q(1)
    for i in range(200, 0, -2):
        v = trim(1-y*v/(i*(i+1)))
    return trim(x*v)


def fade(t):
    assert 0 < t < 3
    v = Q(1)
    for i in range(160, 0, -1):
        v = trim(1-v*t/(2*i))
    return v


def above(x):
    assert abs(x) > PAD, "need more precision"
    return x > 0


def cell(x, scale=10**9):
    out = ((x-PAD)*scale)//1
    assert out == ((x+PAD)*scale)//1, "undecided rounding"
    return out


def nearest(x):
    return cell(x+Q(1, 2), 1)


def between(x, low, high):
    return above(1000*x-low) and above(high-1000*x)


PI = machin()
ALPHA = (3-Q(isqrt(5*U*U), U))/2
BETA = trim(PI*ALPHA)
T = R*BETA
F = fade(T)
KAPPA = 1+5*(1-F)/16-(-1+17*T/32-3*(1-F)/4)/2+Q(1, 16)
S1, S2, S3 = [sine(q*BETA) for q in (1, 2, 3)]
C1, C2, C3 = [sine(PI/2-q*BETA) for q in (1, 2, 3)]
A0 = trim((BETA/2+S3/30)/S1)
D = trim((A0*C1-C3/10)/R)


def checks():
    # Series tails <1 unit. Inner Horner values and products propagating
    # a unit trim are bounded by exp(4). Allow 10^8 units in constants.
    # n<2e14. Even allowing 10^16 amplification forming X, 10^6 in
    # heights and another 10^32 in spacing inversions or scaled costs,
    # the error remains smaller than PAD. No further trims in the rows.
    assert 4**202*U < factorial(202) and 2**161*U < factorial(161)
    assert Q(10**62, U) < PAD
    assert Q(".188")*PI/(2*Q("1.57")**2)+PAD < Q(".121")
    assert 2*R*Q(".371") < 2
    assert Q("1.5")+Q(".7")/4000000+PAD < PI/2
    assert Q(".625")*S1+PAD < Q(".583")
    assert R*max(7*PI/12, PI-2*BETA)/8+PAD < Q(".573")
    assert Q(".583")+Q(".35")/4000000 < Q(".584") < BETA/2-PAD
    assert between(F, 222, 224) and between(KAPPA, 1290, 1310)
    k = 4*10**8
    assert between(A0, 627, 629) and between(D, 126, 128)
    assert A0+Q(".07")/(k*S1)+PAD < Q(".629")
    assert Q(".07")*C1/(R*S1)+PAD < Q(".02")
    assert 4*Q(".929")**3 < 9*Q("1.2")*Q(".55")**2
    a, b, c, d = map(Q, (".25", ".15", ".099", ".086"))
    for j, bound in enumerate((b, c, d), 2):
        assert (Q(".629")+Q(3**j, 30))/R**j < bound
    assert b+a*a < a and c+3*a*b+a**3 < a
    assert (a**4+4*a*c+3*b*b)**2+(d+6*a*a*b)**2 < a*a
    x = Q("3.21")
    assert Q(".02")*x+x*x/8+Q(".65")*(Q(".07")+Q(".65")*x) < 4
    assert 2+Q("2.16")*2*x/8+Q("1.001")*(x/2)**3/6 < 6
    assert Q(".43")*x+Q("1.875")*(Q("1.61")+Q(".8")) < 8
    assert (14+(1+Q("1.61")/k)*81005)/k < Q(".0003")
    for xx in (Q(".601"), Q("-2.542")):
        for delta in (Q(".144"), Q(".148")):
            assert abs(Q(".035")+xx*delta/4) < Q(".060")
    assert Q(".224")*Q(".0623")*(R+Q(1, k))**2 < Q(".1")


def predicted(n, m, s, case, site=1, start=0):
    k, sign = n/R, 1-2*s
    if case < 3:
        b1, b2 = (Q(".625"), 0) if case == 1 else (Q(".624"), Q(".0005"))
        phase, shift = sign*(b1*S1+b2*S2), 0
        rate = sign*(b1*C1+2*b2*C2)/R
    else:
        phase, shift, rate = sign*site*BETA/2, sign*site*Q(".07"), sign*site*D
    out = []
    for j in (m+start, m+start+1):
        x = PI*((n+s)*ALPHA-j)+phase
        assert abs(x)+PAD < Q("3.2") and abs(j-m) <= 1
        correction = KAPPA+x*x/8+(shift-x*(s/R+rate))/2
        out.append(F*(1+x/(2*k)+correction/k**2))
    return out


def perturb(pair, n, b):
    bias = F*Q(".002")*b*(R/n)**2
    return pair[0]+bias, pair[1]-bias


def cost(n, s, reports, targets):
    bias = max(abs(x-y) for x, y in zip(reports, targets))
    return (bias+Q(".0003")*F*(R/n)**2)*(n+s)**2


def camera(h, l):
    assert above(h-F) and above(F-l)
    def v(x):
        w = x/F-1
        return w-w*w/2
    high, low = v(h), v(l)
    d = high-low
    assert d > Q(1, 10**15)
    return R*PI/(2*d), high/d-d/2


def decode(first, second):
    estimate, f = camera(*first)
    p, g = 0, f
    if second:
        other = camera(*second)[1]
        p = nearest(f-other)
        g = (f+other+p)/2
    lo = max(10**7, -cell(R*Q(".371")-estimate, 1))
    hi = cell(estimate+R*Q(".371"), 1)
    distances = {}
    for num in range(lo, hi+1):
        angle = num*ALPHA-g
        distances[num] = PI*abs(angle-nearest(angle))
    keep = [num for num, d in distances.items() if above(Q(".584")-d)]
    return p, lo, hi, distances, keep[0] if len(keep) == 1 else -1


def save(file, fields, rows):
    with Path(__file__).resolve().with_name(file).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    checks()
    fib = [0, 1]
    while len(fib) < 72:
        fib.append(fib[-1]+fib[-2])
    tests, controls, misses = [], [], []
    for i in (45, 46, 50, 60, 70):
        n, m = fib[i], fib[i-2]
        assert 10**9 < n < 2*10**14 and n+1 < fib[i+1]
        assert n*abs(n*ALPHA-m)+PAD < Q(".45")
        target = [predicted(n, m, s, 3) for s in range(2)]
        for b in (-1, 1):
            pair = perturb([(x+y)/2 for x, y in zip(*target)], n, b)
            estimate = camera(*pair)[0]
            costs = [cost(n, s, pair, target[s]) for s in range(2)]
            assert max(costs)+PAD < Q(".1")
            controls.append((i, b, n, *(cell(x, 10**42) for x in pair),
                             cell(estimate-n), nearest(estimate), *map(cell, costs)))
            edges = (506, 507) if b < 0 else (493, 494)
            if not (between(estimate-n, *edges) and nearest(estimate) == n+(b < 0)
                    and all(between(c, 73, 90) for c in costs)):
                misses.append(("spacing", i, b))
            for s in (0, 1):
                for a in (1, 2, 3, 4):
                    j2 = -int(a == 4 and s == 0)
                    if a < 3:
                        peaks = predicted(n, m, s, a)
                        first, second = perturb(peaks, n, b), None
                        assert cost(n, s, first, peaks)+PAD < Q(".1")
                        near, far = (581, 583), (616, 620)
                    else:
                        first = pair
                        second = predicted(n, m, s, a, 3-a, j2)
                        assert cost(n, s, second, second)+PAD < Q(".1")
                        near, far = ((299, 301), (899, 901)) if a == 3 else (
                            (-1, 1), (1199, 1201))
                    p, low, high, vals, answer = decode(first, second)
                    actual, other = vals.get(n+s), vals.get(n+1-s)
                    tests.append((i, b, s, a, n+s, 0, j2, p, low, high,
                                  cell(actual) if actual is not None else -1,
                                  cell(other) if other is not None else -1, answer))
                    if not (p == j2 and low == n and high == n+1 and answer == n+s
                            and between(actual, *near) and between(other, *far)):
                        misses.append((i, b, s, a))
    assert len(tests) == 80 and len(controls) == 10
    save("tests.csv", "i b s a ntrue j1 j2 p first last distance other answer", tests)
    save("controls.csv", "i b n h l spacing rounded cost0 cost1", controls)
    print("500 wrote", len(tests), "tests and", len(controls), "controls")
    print("500 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
