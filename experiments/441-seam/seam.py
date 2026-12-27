"""441. Exact harmonic budgets and sufficient displacements on a seam."""
import csv
from fractions import Fraction as F
from math import factorial
from pathlib import Path


BASE = Path(__file__).resolve().parent
SIZES = (4, 5, 6, 7, 10, 20, 40, 80)


def kernel():
    def arc(q):
        low = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(128))
        return low, low+F(1, 257*q**257)

    a, b = arc(5)
    c, d = arc(239)
    x, y = F(31415, 10000), F(22, 7)
    assert x < 16*a-4*d < 16*b-4*c < y
    for g in (1, 2):
        v = F(7*g, 32)
        assert (y*v)**2 < 6
        assert 2*v-2*y*y*v**3/9 > F(g, 3)
    assert 32/(7*x*x) < F(464, 1000)
    assert 1024/(49*x**3)+16/(49*x) < F(78, 100)
    assert F(464, 3000)+F(78, 900) < F(1, 4)


def costs(size):
    n = size**2
    j = 4*n
    labels = set(range(2, n+1))
    for i in range(2, size+1):
        labels.difference_update(range(2*i, n+1, i))
    p = max(labels)
    gap = n-p
    assert 2 <= gap and 8*gap < j and n not in labels and n-1 not in labels
    assert (size not in (10, 20, 40, 80)) or gap == 3
    count, label = j//2, (j-gap+1)//2
    assert label == {5: 49, 6: 70, 10: 199}.get(size, label)
    for d, g in ((count, 1), (label, gap)):
        assert 2*d-1 <= j-g < 2*d+1
    m = label+1
    r = j-2*m+1
    assert m*16 > 7*j and 1 <= r < gap
    prefix = [0]
    for i in range(1, n+1):
        prefix.append(prefix[-1]+(i in labels))

    jump = small = tail = last = 0
    for b in range(2, n+1):
        # Long differences have A <= B-r-1. In every pair A <= p.
        end = max(0, b-r-1)
        upper = b in labels
        jump += end-prefix[end] if upper else prefix[end]
        assert b <= p if upper else prefix[end] <= prefix[p]
        for a in range(end+1, b):
            if (a in labels) == upper:
                continue
            delta, g = b-a, n-b
            assert 1 <= delta <= r and delta+g == n-a >= gap
            assert 1 <= r+1-delta <= g
            if g == delta == 1:
                last += 1
            elif g < 3:
                assert g == 2 or delta >= 2
                small += 1
            else:
                assert 4*m > 7*g
                tail += 1
    total = jump+small+tail+last
    assert total == len(labels)*(n-len(labels))
    assert last == (gap == 2)
    saving = count-label
    assert saving == gap//2
    return size, n, j, p, gap, count, label, saving, j*saving, total, jump, small, tail, last


def bits(u, v):
    # The largest integer strictly below u/v.
    result = ((u-1)//v).bit_length()
    assert result > 0 and v << (result-1) < u <= v << result
    return result


def displacement(size, j, g):
    a = j//4-g
    k = j-g
    d = (k+1)//2-1
    m = 2*d+1
    assert k-m in (0, 1) and 8*k > 7*j and 8*a > j
    u, v = (2*k)**(2*d), factorial(d)**2
    assert u >= v
    c = bits(u, v)
    # C=u/v, r=v/h and epsilon=1/w.
    h = 16*m*(d+1)*k*u
    b = bits(4*g*u*h, v*v)
    w = 1 << b
    assert 4*22*d*m*u < 7*h
    assert 4*g*u*h <= v*v*w
    assert 8*(k*v*w+g*h) < h*w
    assert j < (j-g)*w and w > 1

    bottom = F(8*a-k+1, 8*k)
    top = F(8*a+k-1, 8*k)
    assert F(1, 8*k) < bottom < top < F(2, 7)+F(1, 8)
    assert F(2, 7)+F(1, 8)+F(1, 8*k) < F(k, j)
    offset = F(g, w)
    initial = k*(bottom+top)/2-offset
    assert initial+offset == a
    assert initial+g-offset+2*offset == j//4
    return size, j, g, a, k, d, m, k-m, c, b


def write(name, fields, rows):
    with (BASE/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)


def main():
    kernel()
    table = [costs(size) for size in range(4, 81)]
    checks = {
        "last": 10 <= sum(row[-1] for row in table) <= 24,
        "coverage": all(any(row[k] for row in table) for k in range(-4, 0)),
        "saving": max(row[7] for row in table) >= 7,
    }
    shifts = []
    for size in SIZES:
        row = table[size-4]
        j = row[2]
        for g in (1, row[4]):
            result = displacement(size, j, g)
            shifts.append(result)
            checks[f"size {size} gap {g}"] = 6*j < result[-1] < 7*j
        checks[f"smaller {size}"] = shifts[-1][-1] < shifts[-2][-1]

    assert len(table) == 77 and len(shifts) == 16
    write("costs.csv", "M N J p G count label saving products pairs jump small tail last", table)
    write("shifts.csv", "M J g A K d m unused c b", shifts)
    print("441 forecast misses", [key for key, ok in checks.items() if not ok])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
