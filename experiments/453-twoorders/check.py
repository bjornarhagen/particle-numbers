"""453. Audit by divisor identities, the corner count, and all opposite pairs."""
import argparse
import csv
from pathlib import Path


BASE = Path(__file__).resolve().parent


def rows(path, heading, total):
    with (BASE/path).open("r", newline="", encoding="ascii") as stream:
        title, *content = csv.reader(stream)
    assert title == heading.split() and len(content) == total
    for line in content:
        row = tuple(map(int, line))
        assert len(row) == len(title) and list(map(str, row)) == line
        yield row


def ideal(top):
    x = [0]*(top+1)
    y = [0]*(top+1)
    primes = [False]*(top+1)
    for n in range(1, top+1):
        divisors = [d for d in range(1, n+1) if n % d == 0]
        x[n] = sum(d for d in divisors if d % 4)
        y[n] = sum(d**3 if d % 2 else -d**3 for d in divisors)
        primes[n] = len(divisors) == 2
    return x, y, primes


def need_bits(num, den):
    if num == 0:
        return -1
    # Need 2^b strictly above den / num, equality gives a collision.
    b = (den//num).bit_length()
    assert num*2**b > den and (b == 0 or num*2**(b-1) <= den)
    return b


def selection(x, y, center, width, model):
    if x < 3:
        assert model == 0
        return False, False
    if x == 3:
        assert y < 0
        assert -y+width <= center if model else -y-width >= center
        return -y < center, -y < center
    if x == 4:
        assert y == 28 and model == 1
        return True, True
    # At the limiting budget the rescaled first error is below 1/8.
    # Bound the product error without using an angle estimate.
    assert abs(y) >= (126 if model or y > 0 else 196)
    assert 8*width*x+abs(y)+width < 8*x*abs(y)
    target = 1+(x-1)**3
    if y > 0:
        if model:
            assert y == target and width <= 32
        else:
            assert y <= target-972 and y+width <= target-32
    else:
        assert not model
    unsigned = target-32 < abs(y) < target+32
    return unsigned and y > 0, unsigned


def audit(details):
    tests = rows("tests.csv", "M J n x y prime rule no_sign", 2836)
    controls = rows("controls.csv", "M J t b g p q solo_bits no_sign_errors", 12)
    missed = []
    for m in [2, 3, 5, 10, 16, 32]:
        top, c = m*m, 2*m+1
        x, full, truth = ideal(top)
        primes = [n for n in range(1, top+1) if truth[n]]
        others = [n for n in range(1, top+1) if not truth[n]]
        for j in [8*top, 8*top-2]:
            y = full[:]
            assert 4*top < j and 8*top-(2*m-1) < j
            corner = 8*top-j
            if corner:
                assert corner == 2
                y[corner] -= 2**8//16
            assert x[2] == x[4] == 3 and full[2] == -7 and full[4] == -71
            center = -(y[2]+y[4])//2
            width = y[2]+center
            assert y[4]+width == -center and width == (24 if corner else 32)
            t = width*16
            assert t == (384 if corner else 512) and t < c**4
            if corner:
                assert (-y[2] < 39) and (39+y[2])*16 == 256
            wrong = 0
            for n in range(1, top+1):
                assert (x[n] == 3) == (n >= 2 and (n & (n-1)) == 0)
                assert (x[n] == 4) == (n == 3)
                assert (x[n] == 1) == (n == 1)
                assert x[n] != 2 and (y[n] > 0) == bool(n % 2)
                decision, unsigned = selection(x[n], y[n], center, width, truth[n])
                expected = (m, j, n, x[n], y[n], truth[n], decision, unsigned)
                assert next(tests) == expected
                if decision != truth[n] or (x[n] == 3 and (-y[n] < 39) != truth[n]):
                    missed.append(("rule", m, j, n))
                if unsigned != truth[n]:
                    missed.append(("lengths", m, j, n))
                    wrong += 1
            g, p, q = min((abs(abs(y[a])-abs(y[b])), a, b)
                          for a in primes for b in others)
            if g != (6 if not corner else 22):
                missed.append(("solo", m, j, g))
            b = need_bits(t, c**8)
            if m == 10 and b != 27:
                missed.append(("bits", j, b))
            row = (m, j, t, b, g, p, q, need_bits(8*g, c**8), wrong)
            assert next(controls) == row
            if details:
                print("453 controls", *row)
    assert list(tests) == list(controls) == []
    print("453 checked 2836 reports, 12 controls and all solo pairs")
    print("453 missed predictions", missed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
