"""456. Enclose the characteristic-wave deficit by integrating even moments."""
import csv
from fractions import Fraction as Q
from math import comb, factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
S = 1 << 256
PAD = 1 << 96
MISSES = []
FIRST = {3: (28, 29), 6: (36, 38), 10: (48, 49)}


def arc(d):
    # atan(1/d) in S units. The alternating tail costs <1 tick.
    assert d**221 > S
    return sum((-1)**j*(S//((2*j+1)*d**(2*j+1))) for j in range(110))


PI = 16*arc(5)-4*arc(239)
ALPHA = (3*S-isqrt(5*S*S))//2
# Error accounting in integer ticks of 1/S. PI is within 2^12 and
# ALPHA within one. Even multiplying ALPHA by n<2^45 before reducing
# the angle leaves r within 2^49. Trig function derivatives on the
# real line have magnitude at most one. For sine with |x|≤2 the
# coefficient update contracts (factor ≤4/6) and each division costs
# <1 tick. Even 65*65 ticks cover all floors. Thus all angle inputs,
# including the meeting of two small terms, are within 2^51. The
# integrated sin² has the same unit derivative bound in each argument.
# Its internal errors are bounded below in mean(). Remaining products,
# q and final differences fit comfortably within 2^96 ticks.


def sine(x):
    assert abs(x) <= 2*S
    assert 2**131*S < factorial(131)
    term = total = x
    for i in range(1, 65):
        term = (-term*x*x)//(S*S*(2*i)*(2*i+1))
        total += term
    return total


def point(angle):
    return sine(angle)**2//S


def powers(x):
    ans = [S]
    assert abs(x) <= S
    for _ in range(96):
        ans.append(ans[-1]*x//S)
    return ans


def mean(r, a):
    # Taylor-expand sin²(r+a cos χ) before integrating. With
    # |2(r+a cos χ)|≤1 the first omitted term is below 1/S.
    assert 2*(abs(r)+abs(a)) <= S and factorial(98) > S
    pr, pa = powers(r), powers(a)
    moments = [S]
    for i in range(1, 49):
        moments.append(moments[-1]*(2*i-1)//(2*i))
    result = 0
    # For the fixed input r,a, the powers and moments have absolute
    # error ≤96 ticks each. Truncated products have error <300 ticks.
    # The absolute coefficient sum is ≤sum 4^j/j! < 100.
    for i in range(1, 49):
        j = 2*i
        term = sum(comb(j, t)*(pr[j-t]*pa[t]*moments[t//2]//(S*S))
                   for t in range(0, j+1, 2))
        result += ((-1)**(i+1) * 2**(j-1)*term)//factorial(j)
    return result


def constants():
    # Positive series for cosh(3√3), with the tail starting at 16.
    assert 27*2 < 33*34
    upper = sum(Q(27**i, factorial(2*i)) for i in range(16))
    upper += 2*Q(27**16, factorial(32))
    assert upper < 100
    angle = PI*ALPHA//S
    assert angle > PAD and 5*(angle+PAD) < 6*S
    C = Q(17, 16)
    R = Q(5, 2)
    assert 3*Q(9, 8)**2-C < 3 and 3-C < 2
    assert 1+3*C+12*Q(1, 4)/R < Q(11, 2)
    assert Q(11, 2)*100*R < 1400 and Q(1400, 16000) < Q(1, 8)
    assert Q(95, 100)*Q(89, 100)**2 > Q(3, 4)
    assert Q(95, 100)*Q(9, 10)**2/2 > Q(3, 8)
    assert Q(1400, 32000)*(2+Q(1400, 16000)) < Q(1, 8)
    val = sine(angle)
    assert 10*(val-PAD) > 9*S
    return val


def residual(j, fib):
    n = fib[j]
    assert 16000 <= n < 2**45
    r = PI*(n*ALPHA-S*fib[j-2])//S
    assert n*(abs(r)+PAD) < 2*S
    q = (2800*n+1400**2)*S//(n*n)
    return n, r, q


def output(z):
    lower = (z-PAD)*10**18//S
    assert lower == (z+PAD)*10**18//S, ("open floor", z)
    return lower


def check(tag, value, expected=True):
    assert abs(value) > PAD, ("open comparison", tag)
    if (value > 0) != expected:
        MISSES.append(tag)


def produce():
    factor = constants()
    fib = [0, 1]
    while fib[-1] < 32000*16**2*2**20:
        fib.append(fib[-1]+fib[-2])
    tests, controls = [], []
    for b, (p, w) in FIRST.items():
        a = factor//2**b
        for j in range(22, 51):
            n, r, q = residual(j, fib)
            scores = (point(r+a)-q, mean(r, a)-q, point(r)-q)
            for name, result, predicted in zip(("point", "mean", "node"), scores,
                                                (j >= p, j >= w, False), strict=True):
                check((name, b, j), result, predicted)
            tests.append((b, j, n, *map(output, scores)))
        unbiased = mean(0, a)
        for m in (1, 3, 7, 16):
            minimum = 32000*m*m*2**(2*b)
            j = next(i for i, n in enumerate(fib) if n >= minimum)
            n, r, q = residual(j, fib)
            value = a*sine(PI//(2*m))//S-abs(r)
            assert 100*m*2**b*(value-PAD) > 89*S and 3*(value+PAD) < S
            sites, all_counts = point(value)-q, unbiased-q
            for t in ([7, 18] if m >= 7 else [7]):
                check(("sites", b, m, t), sites-t*S//(10*minimum//32000))
            check(("all counts", b, m), all_counts-33*S//(100*2**(2*b)))
            controls.append((b, m, j, n, output(sites), output(all_counts)))
    return tests, controls


def save(name, fields, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as stream:
        file = csv.writer(stream, lineterminator="\n")
        file.writerow(fields.split())
        file.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    tests, controls = produce()
    assert len(tests) == 87 and len(controls) == 12
    save("tests.csv", "b j n point mean node", tests)
    save("controls.csv", "b m j n sites all_counts", controls)
    print("456 produced 87 bounds and 12 controls")
    print("Forecast misses", len(MISSES), MISSES)
