"""495. Contract toward each peak center in physical time, then compare heights."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path


UNIT = 10**96
PAD = Q(1, 10**40)
R = Q(5, 2)


def trim(x):
    return Q((x*UNIT)//1, UNIT)


def machin():
    def arctan(q):
        lower = sum(Q((-1)**r, (2*r+1)*q**(2*r+1)) for r in range(90))
        return lower, lower + Q(1, 181*q**181)
    a, b = arctan(5)
    c, d = arctan(239)
    assert trim(16*a-4*d) == trim(16*b-4*c)
    return trim(16*a-4*d)


def sine(x):
    assert abs(x) <= 4
    square, total = trim(x*x), Q(1)
    for j in range(160, 1, -2):
        total = trim(1-total*square/(j*(j+1)))
    return trim(x*total)


def fade(t):
    assert 0 < t <= 3
    total = Q(1)
    for j in range(120, 0, -1):
        total = trim(1-t*total/(2*j))
    return total


def kappa(t, a):
    return 1+5*(1-a)/16 - (-1+17*t/32-3*(1-a)/4)/2 + Q(1, 16)


def above(x):
    assert abs(x) > PAD, "undecided comparison"
    return x > 0


def cell(x, scale):
    low = ((x-PAD)*scale)//1
    assert low == ((x+PAD)*scale)//1, "undecided rounding"
    return low


PI = machin()
ALPHA = (3-Q(isqrt(5*UNIT**2), UNIT))/2
T = R*PI*ALPHA
MARK = fade(T)


def checks():
    # Machin and sqrt errors <=1 unit. Series remainders cost <1 unit.
    # Trims in sine and fade cost <10^5 units including the squared
    # argument. For sine, the products amplifying a trim sum to at
    # most exp(4), and each inner Horner value is also below exp(4).
    assert 4**162*UNIT < factorial(162) and 2**121*UNIT < factorial(121)
    # n<2*10^8. Even for the tuned angle the argument and amplitude
    # errors stay below 10^-84. The center iteration contracts by
    # <2*10^-7. Thirteen steps and all trims cost <10^-81 in time.
    # Before the divisions by d, allow 10^-77 in all height quantities.
    # Each of the two division stages costs a factor <10^18 since
    # d>10^-8 and the numerators have magnitude <10.
    assert (Q(2, 10**7)**13 + Q(1, 10**82)) < Q(1, 10**81)
    assert Q(10**36, 10**77) < PAD
    assert above(T-Q("2.9999")) and above(Q("2.99999")-T)
    assert above(fade(Q(3))-Q(".222")) and above(Q(".224")-MARK)
    assert above(kappa(T, MARK)-Q("1.29")) and above(Q("1.31")-kappa(T, MARK))
    assert above(sine(2*T/R)-Q(".67"))
    k = 4000000
    v = Q(1, k)
    assert above(3-T-Q("7.1")*v)
    assert above(Q("5.5")*(1-v/4)-3*PI/2-Q(".75"))
    assert above(PI/2-Q(".75")-Q(".81")*(1+v/4))
    assert Q("2.59")+Q(".52")*6-72/PI**2 < -Q(".021")
    assert Q(6**3, 6)+18+Q("6.01")*17/32 < 58
    assert 58*14+Q("1.313")*36+Q("6.01")*5/32 < 870
    assert (870+45+Q(".51")*6*54)*v + 3 + Q(".76") < 5
    assert 81005*v+Q(".1")/(R**2*Q(".222")) < Q(".093")
    tail = Q("1.001")*Q("2.75")**3/6 + Q("2.751")*Q("1.97")
    tail += Q(".43")*Q("5.5")+6*Q("5.501")/2
    assert Q(".093")+tail*v < Q(".094")
    assert above(PI/(2+v/2)-Q(".188")*v-Q("1.57"))
    assert above(Q("1.571")-PI/(2-v/2)-Q(".188")*v)
    assert Q("5.5")**2*(1+4*v)/8 < Q("3.79")
    assert Q("1.31")-Q("1.57")**2/2+Q(".094")*(1+4*v) < Q(".174")
    assert above(Q(".35")-PI*Q(".174")/Q("1.57")-Q("3.79")*v)
    assert above(PI*Q(".478")-Q("1.5"))
    assert above(PI*Q("1.57")/4-Q("1.23")) and above(Q("1.24")-PI*Q("1.571")/4)
    assert 566+350 < 1230 and 1240+350 < 2200
    assert Q(".061")*Q(".224")*R*R < Q(".1")


@lru_cache(maxsize=None)
def center(n, j, harmonic, delta):
    k = n/R
    t = j*PI/k
    if delta:
        for _ in range(13):
            t = trim((j*PI-delta*sine(harmonic*t/R))/k)
    a = fade(t)
    assert above(Q(".224")-a) and above(a-Q(".222"))
    return a, kappa(t, a)


def camera(n, m, harmonic, delta, bias):
    k = n/R
    values = []
    for j in range(m-1, m+2):
        a, kap = center(n, j, harmonic, delta)
        b = a*(1+(kap+Q(bias, 25))/k**2)
        w = b/MARK-1
        values.append(trim(w-w*w/2))
    assert above(values[0]) and above(-values[2])
    index = int(above(values[1]))
    h, l = values[index:index+2]
    d = h-l
    assert above(k*d-Q("1.57")) and above(Q("1.571")-k*d)
    assert d > Q(1, 10**8)
    return index-1, d, h/d


def test(n, m, ell, amp, bias):
    j1, d1, raw1 = camera(n, m, ell, amp, bias)
    j2, d2, raw2 = camera(n, m, ell, (-1)**ell*amp, bias)
    f1, f2 = raw1-d1/2, raw2-d2/2

    def metric(left, right, parity):
        p = cell(left-right+Q(1, 2), 1) if parity else 0
        midpoint = (left+right-p)/2
        q = 8*abs(midpoint-cell(midpoint+Q(1, 2), 1))/(d1+d2)
        return p, q, int(above(1-q))

    p, score, call = metric(f1, f2, True)
    plain = metric(raw1, raw2, True)[-1]
    naive = metric(f1, f2, False)[-1]
    return j1, j2, p, score, call, plain, naive


def expected(i, r, a, result):
    j1, j2, p, score, call, plain, naive = result
    pure = -int(i % 2 and r == 3)
    offsets = [(pure, pure), (0, -1), (-1, 0), (-1, 0), (0, -1)]
    left, right = ((25, 65), (160, 205), (385, 435))[r-1]
    return ((j1, j2) == offsets[a] and p == j2-j1 and above(100*score-left)
            and above(right-100*score) and call == int(r == 1)
            and plain == int(r == 2 and i % 2) and naive == int(r == 1 and a == 0))


def save(name, fields, rows):
    with Path(__file__).resolve().with_name(name).open("w", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(fields.split())
        table.writerows(rows)


def main():
    checks()
    fib = [0, 1]
    while len(fib) <= 42:
        fib.append(fib[-1]+fib[-2])
    tests, controls, misses = [], [], []
    for i in range(36, 40):
        for r in range(1, 4):
            n, m = r*fib[i], r*fib[i-2]
            assert 10**7 <= n < 2*10**8 and (n in fib) == (r == 1)
            assert m == cell(n*ALPHA+Q(1, 2), 1)
            for a, (ell, tenths) in enumerate(((0, 0), (1, 6), (1, -6), (3, 1), (3, -1))):
                for bias in range(-1, 2):
                    result = test(n, m, ell, Q(tenths, 10), bias)
                    tests.append((i, r, a, bias, n, *result[:3], cell(result[3], 10**9),
                                  *result[4:]))
                    if not expected(i, r, a, result):
                        misses.append((i, r, a, bias))
            tuned = trim(-PI*(n*ALPHA-m)/sine(2*T/R))
            for c, delta in enumerate((Q(".24"), tuned), 1):
                assert above(Q(".26")-abs(delta))
                _, _, p, score, call, _, _ = test(n, m, 2, delta, 0)
                scaled = score*R/n if c == 1 else score
                delta_out = 240000000000 if c == 1 else cell(delta, 10**12)
                controls.append((i, r, c, n, delta_out, p, cell(score, 10**9), call))
                low, high = (12, 14) if c == 1 else (9, 13)
                if not (p == 0 and call == int(c == 2) and
                        above(100*scaled-low) and above(high-100*scaled)):
                    misses.append(("even", i, r, c))
    assert len(tests) == 180 and len(controls) == 24
    save("tests.csv", "i r a b n j1 j2 p score call uncorrected unaligned", tests)
    save("controls.csv", "i r c n delta p score call", controls)
    print("495 wrote", len(tests), "odd-profile and pure cases and", len(controls), "controls")
    print("495 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
