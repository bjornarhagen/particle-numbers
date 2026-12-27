"""441. Replay the two integer tables by differences and product trees."""
import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path


HERE = Path(__file__).resolve().parent


def read(file, header, count):
    with (HERE/file).open(newline="") as stream:
        names, *rows = csv.reader(stream)
    assert names == header.split() and len(rows) == count
    for row in rows:
        data = tuple(map(int, row))
        assert len(data) == len(names) and [str(x) for x in data] == row
        yield data


def constants():
    below = extra = Q(0)
    for base in (2, 3):
        for t in range(128):
            below += Q(4*(-1)**t, (2*t+1)*base**(2*t+1))
        extra += Q(4, 257*base**257)
    a, b = Q(31415, 10000), Q(22, 7)
    assert a < below < below+extra < b
    for gap in range(1, 3):
        v = Q(7*gap, 32)
        assert b*b*v*v < 6
        assert 9*(2*v-Q(gap, 3)) > 2*b*b*v**3
    assert 32*1000 < 464*7*a*a
    assert 100*(1024+16*a*a) < 78*49*a**3
    assert (464*3+780)*4 < 3**2*1000


def classes(size):
    n = size*size
    j = n << 2
    excluded = {a*b for a in range(2, n+1) for b in range(2, n//a+1)}
    excluded.add(1)
    gap = next(k for k in range(n) if n-k not in excluded)
    p = n-gap
    assert gap >= 2 and 2*p > n
    if size in (10, 20, 40, 80):
        assert p == n-3
    saving = gap//2
    whole = 2*n
    label = whole-saving
    assert 2*label-1 <= j-gap < 2*label+1
    assert 2*whole-1 == j-1
    if size in (5, 6, 10):
        assert label == {5: 49, 6: 70, 10: 199}[size]
    r = 2*saving-1
    assert 0 < r < gap and r == j-2*(label+1)+1
    assert 4*(label+1) > 7*n

    pairs = len(excluded)*(n-len(excluded))
    # For larger differences (5) is automatic since the lower count
    # of any opposite-label pair is at most the last prime.
    small = tail = last = 0
    for step in range(1, r+1):
        for a in range(1, n-step+1):
            if (a in excluded) == (a+step in excluded):
                continue
            g = n-a-step
            assert g+step >= gap and g >= r+1-step >= 1
            if g >= 3:
                assert 4*(label+1) > 7*g
                tail += 1
            elif g+step == 2:
                assert g == step == 1
                last += 1
            else:
                assert g in (1, 2) and (step > 1 or g == 2)
                small += 1
    jump = pairs-small-tail-last
    assert jump >= 0 and last == int(gap == 2)
    return (size, n, j, p, gap, whole, label, saving, 2*j*n-j*label,
            pairs, jump, small, tail, last)


def ratio(lo, hi, base):
    # Form the numerator and denominator without dividing during the product.
    if lo == hi:
        return base, lo
    cut = (lo+hi)//2
    a, b = ratio(lo, cut, base)
    x, y = ratio(cut+1, hi, base)
    return a*x, b*y


def upward(x, y):
    q = x.bit_length()-y.bit_length()
    assert q >= 0
    q += int(y*(1 << q) < x)
    assert q > 0 and y*2**(q-1) < x <= y*2**q
    return q


def shift(size, gap):
    n = size**2
    j = 4*n
    k = j-gap
    a = n-gap
    d = 2*n-gap//2-1
    active = 2*d+1
    missing = k-active
    assert missing == (gap+1) % 2
    top, bottom = ratio(1, d, 2*k)
    c = upward(top*top, bottom*bottom)
    scale = 16*active*(d+1)*k
    b = upward(scale*4*gap*top**4, bottom**4)

    assert top >= bottom and 88*d*active < 7*scale
    # Twice the first displacement bound, compared to the cube radius.
    power = 2**b
    radius_top = bottom**2
    radius_base = scale*top**2
    assert 4*gap*top**2*radius_base <= power*bottom**2*radius_top
    assert 8*k*radius_top*power+8*gap*radius_base < radius_base*power
    assert k*power > j and power > 1
    center = Q(a, k)
    span = Q(k-1, 8*k)
    margin = Q(1, 8*k)
    assert center > margin+span
    assert center+span < Q(23, 56)
    assert center+span+margin < Q(k, j)
    assert Q(k, j) > Q(7, 8)
    # Equal and opposite offsets cancel. Work in units of epsilon.
    common = k*center*power-gap
    assert common+gap == a*power
    assert common+2*gap+gap*(power-1) == n*power
    return size, j, gap, a, k, d, active, missing, c, b


def audit(details):
    constants()
    hits, misses, failures = 0, [], []

    def test(key, passed, forecast=False):
        nonlocal hits
        if passed:
            hits += 1
        elif forecast:
            misses.append(key)
        else:
            failures.append(key)

    costs = read("costs.csv", "M N J p G count label saving products pairs jump small tail last", 77)
    shifts = read("shifts.csv", "M J g A K d m unused c b", 16)
    data = {}
    for size in range(4, 81):
        row = classes(size)
        test(("costs", size), next(costs) == row)
        data[size] = row
        if details:
            print(*row)
    totals = [sum(row[i] for row in data.values()) for i in (10, 11, 12, 13)]
    test("last", 10 <= totals[-1] <= 24, True)
    test("coverage", min(totals) > 0, True)
    test("saving", any(row[4] >= 14 for row in data.values()), True)

    for size in (4, 5, 6, 7, 10, 20, 40, 80):
        bits = []
        for g in (1, data[size][4]):
            row = shift(size, g)
            test(("shifts", size, g), next(shifts) == row)
            bits.append(row[-1])
            test(("size", size, g), 24*size*size < row[-1] < 28*size*size, True)
            if details:
                print(*row)
        test(("smaller", size), bits[0] > bits[1], True)

    print("441 checked 77 harmonic budgets and 16 seam shifts.")
    print("Hits", hits)
    print("Misses", len(misses), misses)
    print("Unresolved", len(failures), failures)
    if failures:
        raise SystemExit("Resolve check differences before using the affected results")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
