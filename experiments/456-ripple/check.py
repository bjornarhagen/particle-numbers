"""456. Verify the bounds using recurrence errors and the cosine mean."""
import argparse
import csv
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 10**96
TOL = 10**32
MISSES = []


def atan_inverse(n):
    # Each division floors by less than a tick, and the first omitted
    # alternating term is smaller still.
    assert n**381 > W
    return sum((-1)**i * (W//((2*i+1)*n**(2*i+1))) for i in range(190))


def bisection():
    lo, hi = 2*W, 3*W
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid*mid < 5*W**2:
            lo = mid
        else:
            hi = mid
    assert lo*lo < 5*W**2 < hi*hi
    return lo


PI = 4*(atan_inverse(2)+atan_inverse(3))
BETA = (bisection()-W)//2
# Work in ticks of 1/W. PI and BETA cost under 2000 and 2 ticks
# respectively. Up to 80 multiplications by BETA propagate <300
# ticks to its powers. All arguments cost under 10^5 ticks. Cosine
# and the mean of cos(2a cos χ) have derivatives bounded by 1 and 2.
# Their internal truncations cost <10^5 ticks each. Final products
# and divisions by two are bounded with TOL=10^32 ticks of slack.


def cosine(x):
    assert abs(x) <= 2*W and 2**130*W < factorial(130)
    total = term = W
    # The first step can double a previous error. Later steps all
    # contract, so the 64 floors cost less than 65² ticks in sum.
    for i in range(1, 65):
        term = -term*x*x//(W*W*(2*i-1)*(2*i))
        total += term
    return total


def circle(a):
    # The mean of cos(2a cos χ) from its even moments. Update factors
    # are smaller than one. The alternating tail is below one tick.
    assert abs(a) < W and factorial(53)**2 > W
    total = term = W
    for i in range(1, 53):
        term = -term*a*a//(W*W*i*i)
        total += term
    return total


def constants():
    arg = PI*(W-BETA)//W
    assert 0 < arg < (6*W)//5-TOL
    # From term 8 onward, ratios in cosh(3√3) are below 1/10.
    assert 270 < 17*18
    den = factorial(16)
    partial = sum(27**j*(den//factorial(2*j)) for j in range(8))
    assert 9*partial+10*27**8 < 900*den
    assert 27*9-68 < 3*64  # radial derivative at 9/8
    assert 80+3*17*5+12*8 < 440  # 1+3C+12δ/R < 5.5
    assert 550*5 < 2*1400 and 8*1400 < 16000
    assert 8*1400*(2*16000+1400) < 32000*16000
    assert 19*89**2 > 15*100**2 and 4*19*9**2 > 3*20*10**2
    sin = cosine(PI//2-arg)
    assert sin-TOL > 9*W//10
    return sin


def estimates():
    # F_j and F_{j-1} from a binary split on the index.
    def pair(i):
        if i == 0:
            return 0, 1
        x, y = pair(i//2)
        even, odd = x*(2*y-x), x*x+y*y
        return (odd, even+odd) if i % 2 else (even, odd)

    for j in range(22, 81):
        n, after = pair(j)
        assert n >= 16000
        tiny = PI
        for _ in range(j):
            tiny = tiny*BETA//W
        r = (-1)**j*tiny
        assert (abs(r)+TOL)*n < 2*W
        # Compute 2g+g² as (1+g)²−1.
        q = (n+1400)**2*W//n**2-W
        yield j, n, after-n, r, q


def datum(z):
    assert abs(z) > TOL, ("open sign", z)
    low = (z-TOL)//10**78
    assert low == (z+TOL)//10**78, ("open rounding", z)
    return low


def test(tag, ok):
    if not ok:
        MISSES.append(tag)


def read(name, header):
    with (HERE/name).open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == header.split()
        return [tuple(map(int, row)) for row in reader]


def verify(details):
    factor = constants()
    schedule = list(estimates())
    rows, comparisons = [], []
    for b, first_point, first_mean in [(3, 28, 29), (6, 36, 38), (10, 48, 49)]:
        d = 2**b
        a = factor//d
        average = circle(a)
        for j, n, _, r, q in schedule:
            if j > 50:
                break
            point = (W-cosine(2*(r+a)))//2-q
            half = cosine(2*r)
            uniform = (W*W-average*half)//(2*W)-q
            node = (W-half)//2-q
            rows.append((b, j, n, datum(point), datum(uniform), datum(node)))
            test((b, j, "point"), (point > 0) == (j >= first_point))
            test((b, j, "mean"), (uniform > 0) == (j >= first_mean))
            test((b, j, "node"), node < 0)
            if details and j in (first_point, first_mean):
                print("456 near transition", rows[-1])
        for m in [1, 3, 7, 16]:
            target = 32000*(d*m)**2
            [(j, n, _, r, q)] = [row for row in schedule if row[2] < target <= row[1]]
            angle = a*cosine(PI*(m-1)//(2*m))//W-abs(r)
            assert 100*d*m*(angle-TOL) > 89*W and 3*(angle+TOL) < W
            single = (W-cosine(2*angle))//2-q
            entire = (W-average)//2-q
            comparisons.append((b, m, j, n, datum(single), datum(entire)))
            for margin in (7, 18):
                if margin == 18 and m < 7:
                    continue
                delta = 10*(d*m)**2*single-margin*W
                assert abs(delta) > 10*(d*m)**2*TOL
                test((b, m, margin), delta > 0)
            delta = 100*d*d*entire-33*W
            assert abs(delta) > 100*d*d*TOL
            test((b, m, "mean"), delta > 0)
            if details:
                print("456 controls", comparisons[-1])
    assert len(rows) == 87 and len(comparisons) == 12
    assert read("tests.csv", "b j n point mean node") == rows
    assert read("controls.csv", "b m j n sites all_counts") == comparisons
    print("456 checked 87 analytic bounds and 12 controls.")
    print("Forecast misses", len(MISSES), MISSES)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
