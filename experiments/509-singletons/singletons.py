"""509. Interpolate the launch shifts and bound the common peak targets."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


U = 10**145
PAD = Q(1, 10**90)
R = Q(5, 2)
CASES = [(0, 53), (1, 48), (2, 53), (3, 58), (4, 63), (6, 72), (8, 82)]


def trim(x):
    return Q((x*U)//1, U)


def arctan(d):
    assert U < 261*d**261
    return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(130))


PI = trim(16*arctan(5)-4*arctan(239))
ALPHA = (3-Q(isqrt(5*U*U), U))/2


def trig(x):
    assert 0 < x < 4
    sq = trim(x*x)
    s = c = Q(1)
    for j in range(220, 0, -2):
        s = trim(1-sq*s/(j*(j+1)))
        c = trim(1-sq*c/(j*(j-1)))
    return trim(x*s), c


def exp(x):
    assert abs(x) < 4
    x = trim(x)
    t = Q(1)
    for j in range(220, 0, -1):
        t = trim(1+x*t/j)
    return t


def display(x, digits=9, nearest=True):
    h = Q(1, 2) if nearest else Q(0)
    lo = ((x-PAD)*10**digits+h)//1
    assert lo == ((x+PAD)*10**digits+h)//1, "rounding open"
    return lo


def checks():
    # Constants cost <22 units. For the series the inner Horner values
    # and trim amplification factors are bounded by exp(4). Allow
    # 10^9 units through trig and exp including the constant errors.
    # All sine and cosine differences in the products exceed .1 in
    # magnitude. Eight factors cost under 10^10 in relative propagation
    # and A <10^6. The other large multiplier is a count <10^19.
    # Even allowing another factor 10^12, the PAD guard covers these.
    assert 4**221*U < factorial(221) and Q(10**52, U) < PAD
    b = Q(".01")
    assert max(b, b+b*b, b+3*b*b+b**3, b+7*b*b+6*b**3+b**4) < Q(".25")
    k = 4*10**6
    assert Q(440000)/(1-Q(220000, k*k)) < 440001
    assert PI*k/(4*k-1)+PAD < Q(".79")
    assert Q(440001, k)*(1+Q(1, 4*k)) < PI/2-PAD
    assert PI/R+PAD < 2


def panel(menu):
    if menu == 0:
        num, q, ratios = [6765, 10946], 17711, [ALPHA, 1-ALPHA]
    else:
        num, q = list(range(1, menu+1)), menu+1
        ratios = [Q(j, q) for j in num]
    r = len(ratios)
    delta = Q(1, 10**(r+2))
    points = [trig(ratio*PI) for ratio in ratios]
    cost = Q(0)
    for i, (s, c) in enumerate(points):
        assert s-PAD > Q(".1")
        denom = s
        for j, (_, other) in enumerate(points):
            if i != j:
                diff = abs(c-other)
                assert diff-PAD > Q(".1")
                denom *= diff
        cost += trim(2**(r-1)/denom)
    assert cost < 10**6
    derivative = 6*delta*cost*max(Q(1), r/R)**4
    phase = max(abs(PI*(q*x-j)) for x, j in zip(ratios, num))/delta
    assert min(abs(derivative-Q(".01")), abs(phase-1)) > PAD
    return ratios, num, q, delta, derivative, phase


def upper(n, next_n, q, ratios, derivative, phase):
    assert n < 10**19
    return (derivative < Q(".01") and phase <= 1 and n >= 10**7 and
            n+q < next_n and n*min(ratios[0], 1-ratios[-1])-PAD > 1)


def write(name, fields, rows):
    with Path(__file__).resolve().with_name(name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    checks()
    fib = [0, 1]
    while len(fib) <= 92:
        fib.append(fib[-1]+fib[-2])
    tests, controls, misses = [], [], []
    for menu, first in CASES:
        ratios, nums, q, delta, derivative, phase = panel(menu)
        for index in (first-1, first):
            n = fib[index]
            ratio = (440100+2*q)*R/(n*delta)
            rest = upper(n, fib[index+1], q, ratios, derivative, phase)
            ok = int(rest and ratio < Q(".25"))
            controls.append((menu, index, n, q, display(derivative), display(phase),
                             display(ratio), ok))
            if not rest or ok != int(index == first):
                misses.append(("conditions", menu, index))
        for index in (90, 91):
            n = fib[index]
            k = n/R
            assert upper(n, fib[index+1], q, ratios, derivative, phase)
            assert (440100+2*q)/k < delta/4
            for slot, (ratio, p) in enumerate(zip(ratios, nums), 1):
                if menu == 0:
                    j = display(n*ratio, 0, False)
                else:
                    j = n*slot//q
                x = PI*(n*ratio-j)
                tau = min(PI-4*delta, max(4*delta, x))
                assert abs(tau-x) <= 4*delta
                if menu == 0:
                    lower = (index+slot) % 2 == 1
                    if tau != (4*delta if lower else PI-4*delta):
                        misses.append(("clip", index, slot))
                for b in range(2):
                    assert 1 <= j+b <= n and 1 <= j+p+b <= n+q
                    t = PI*ratio*R
                    answer = exp(-t/2+(tau-b*PI)/(2*k))
                    if (1-2*b)*(answer-exp(-t/2)) <= PAD:
                        misses.append(("sign", menu, index, slot, b))
                    tests.append((menu, index, slot, b, n, q, j+b, j+p+b,
                                  display(tau, 12), display(answer, 60, False)))
    assert len(tests) == 104 and len(controls) == 14
    write("tests.csv", "panel index mark b n q return0 return1 target report", tests)
    write("controls.csv", "panel index n q derivative phase error certified", controls)
    print("509 wrote", len(tests), "peak targets and", len(controls), "controls")
    print("509 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
