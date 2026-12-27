"""367. Independently check the two size-dependent photon bounds."""
import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path


BASE = Path(__file__).resolve().parent


class Uncertain(Exception):
    """Two rational bounds leave a cutoff open."""


def plus(*terms):
    return sum(a for a, _ in terms), sum(b for _, b in terms)


def multiple(n, pair):
    a, b = pair if n >= 0 else pair[::-1]
    return n*a, n*b


def logarithm_small(value):
    assert 1 <= value <= 2
    residue = 1-1/value
    u, v = residue.numerator, residue.denominator
    lo = hi = SCALE
    left = right = 0
    for k in range(1, PRECISION+1):
        lo = lo*u//v
        hi = -((-hi*u)//v)
        left += lo//k
        right -= (-hi)//k
    # Bound the rest by twice the first unused term.
    right -= (-2*hi*u)//(v*(PRECISION+1))
    return left, right


def logarithm(value):
    value = Q(value)
    assert value >= 1
    count = 0
    while value > 2:
        value /= 2
        count += 1
    return plus(multiple(count, TWO), logarithm_small(value))


def root(x):
    target = (x*x-2)*SCALE*SCALE
    a, b = (x-1)*SCALE, x*SCALE
    while b-a > 1:
        c = (a+b)//2
        if c*c <= target:
            a = c
        else:
            b = c
    assert a*a < target < b*b
    return a, b


def cutoff(bound, ceiling):
    # Find the two adjacent powers of two by doubling and bisection.
    assert bound[0] > 0
    left, right = 0, 1
    while TWO[0]*right <= bound[1]:
        right *= 2
    while right-left > 1:
        middle = (left+right)//2
        if middle*TWO[1] < bound[0]:
            left = middle
        else:
            right = middle
    if not left*TWO[1] < bound[0] <= bound[1] < right*TWO[0]:
        raise Uncertain("adjacent powers")
    return right if ceiling else left


def field(pair, divisor=1):
    a, b = (t*10**9//(divisor*SCALE) for t in pair)
    if a != b:
        raise Uncertain("saved precision")
    return a


def less(pair, number):
    if pair[1] < number*SCALE:
        return True
    if pair[0] > number*SCALE:
        return False
    raise Uncertain("threshold")


def constants():
    # Sum through 1/4!, bounding all further term ratios by 1/5.
    term = total = Q(1)
    for k in range(1, 5):
        term /= k
        total += term
    assert 3*total > 8 and total+term/4 < 3
    # At the critical points y=2,3,4 for the cutoff derivatives.
    assert 4/total < 2
    assert 256/total**3+54/total**2 < 22
    assert min(1/(total+term/4), Q(1, 2)) > Q(1, 3)
    for winding in (3, 4):
        dimension = 2*(winding+1)
        assert dimension >= 8
        exponent = Q(7*3, 8*dimension)
        assert exponent <= Q(21, 64)
        assert Q(1, 1-exponent)*Q(11, 9) < 2
        assert 2*10**2*100 == 20000
        # Derivative bounds in terms of (log p)' and p''/p.
        slope = Q(3*winding, 2)
        bend = slope**2+Q(winding, 2)*(9+66)
        assert slope <= 6 and bend <= 186
        grad = winding+2*slope
        cost = 4*((1+winding)*slope+bend)
        assert grad <= 16 and cost <= 864
        # Errors as fractions of alpha², largest at the lower endpoint.
        inverse = Q(1, 127)
        cross = 2*grad*(inverse+inverse**2/2)
        assert 3*inverse+(2+cost)*inverse**2+cross < Q(1, 2)
        assert 3*inverse+(1+winding**2)*inverse**2 < 1
        assert 2*inverse+Q(3, 4)*inverse**2 < 1
        assert 2+Q(3, 4)**2-1-16*Q(1, 8)**2 > 0
        # In the fixed band the two non-core factors are at least 1/2 each.
        assert 2**winding*(2*2*8)**2 <= 128**2


def calculate():
    constants()
    upper, rings, outcomes = [], [], {}
    below, above = [], []
    x = 2**9
    for j in range(10, 25):
        x *= 2
        # Compare Gaussian kernels with relative time x/2.
        dt = Q(x, 2)
        assert dt + x**2/(4*dt) == x
        radius = plus(multiple(10, logarithm(x)), multiple(10, TWO))
        heat = multiple(11, logarithm(1+dt))
        penalty = (2*x+4)*SCALE
        P = plus(TWO, radius, heat, (penalty, penalty))
        U = plus(P, logarithm(200), logarithm(100))
        c = cutoff(U, True)
        u_times_x = multiple(c, TWO)
        assert not less(u_times_x, 2*x)
        if less(u_times_x, Q(201*x, 100)):
            below.append(j)
        upper.append([j, x, field(P), field(U), c, field(u_times_x, x)])

        Z = root(x)
        lo, hi = (Q(128*t, x*SCALE) for t in Z)
        assert 127 < lo < hi < 128
        # In units of 1/alpha compare the ring, band, core and outer edge.
        low_length = Q(Z[0], SCALE)-2*hi-2
        high_length = Q(Z[1], SCALE)-2*lo-2
        assert 5*hi < low_length < high_length
        assert high_length+1 < Q(Z[0], SCALE)
        assert 2*hi+2 < 2*(Q(Z[0], SCALE)-high_length)
        assert low_length-2*hi > 0
        # Combine −log(core upper integral) and log(band lower integral).
        # The common factor 1/alpha cancels.
        a = 2*(low_length-2*hi)-2*hi-2
        b = 2*(high_length-2*lo)-2*lo-2
        p = (a*SCALE//1-logarithm(hi)[1], -((-b*SCALE)//1)-logarithm(lo)[0])
        assert p[0] > 0
        V = plus(p, logarithm(49), multiple(-1, logarithm(50)))
        f = cutoff(V, False)
        v_times_x = multiple(f, TWO)
        assert f > 0 and less(v_times_x, 2*x)
        if not less(v_times_x, Q(199*x, 100)):
            above.append(j)
        rings.append([j, x, field(Z), field(p), field(V), f, field(v_times_x, x), c-f])
        if j > 10:
            # X doubled, so the logarithms cancel from each comparison.
            outcomes["u decrease", j] = c < 2*upper[-2][4]
            outcomes["v increase", j] = f > 2*rings[-2][5]
            outcomes["gap increment", j] = 20 <= c-f-rings[-2][-1] <= 22
    outcomes["first u below 2.01", next(iter(below), None)] = below[:1] == [15]
    outcomes["first v above 1.99", next(iter(above), None)] = above[:1] == [17]
    return upper, rings, outcomes


def compare(name, columns, rows):
    with (BASE / name).open(encoding="ascii", newline="") as file:
        reader = csv.reader(file, strict=True)
        assert next(reader) == columns.split(), name
        saved = list(reader)
    assert len(saved) == len(rows) == 15, name
    for i, (actual, expected) in enumerate(zip(saved, rows, strict=True)):
        assert actual == list(map(str, expected)), (name, i+1)


def main(details):
    global PRECISION, SCALE, TWO
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for PRECISION in (176, 352, 704):
        SCALE = 2**PRECISION
        TWO = logarithm_small(Q(2))
        try:
            upper, rings, results = calculate()
            break
        except Uncertain as why:
            print("unresolved at", PRECISION, "bits", why)
    else:
        raise SystemExit("Unresolved comparisons.")
    compare("upper.csv", "j X minus_log_P U0 c u", upper)
    compare("rings.csv", "j X Z minus_log_p V0 f v gap", rings)
    if details:
        for a, b in zip(upper, rings, strict=True):
            print("X", a[1], "f", b[5], "c", a[4], "gap", b[-1],
                  "v and u in billionths", b[6], a[5])
    print("367 checked 15 upper and 15 ring bounds at", PRECISION, "bits")
    print(len(results)-sum(results.values()), "missed forecasts")
    for key, passed in results.items():
        if not passed:
            print("miss", *key)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
