"""Count dyadic edge shots and test the two deterministic grid cutoffs."""
import csv
from fractions import Fraction as F
from itertools import accumulate, product
from math import factorial
from pathlib import Path


BASE = Path(__file__).resolve().parent
ERR = F(1, 8)
LEVELS = (2, 4, 8, 16, 32, 64)
GUESSES = (32768, 8192, 4096, 2048, 2048, 1024)


def check_constants():
    # pi/4 = atan(1/2) + atan(1/3).
    pi = 4*sum(F((-1)**j, (2*j+1)*x**(2*j+1))
               for x in (2, 3) for j in range(13))
    assert pi**2 < 10 and (8+8*pi+F(4, 3))*4/3 < 48
    for x, bound in ((F(1), F(5, 2)), (F(3, 4), 2)):
        assert sum(x**k/factorial(k) for k in range(5)) > bound
    # 1/x minus its midpoint tangent is (2x-3)²/(9x).
    assert F(4, 3)-F(4, 9)*F(3, 2) == F(2, 3)
    assert F(64)+640/F(5, 2) == 320 and F(3, 2)**2 > 2


def budgets(misses):
    for m, guess in zip(LEVELS, GUESSES, strict=True):
        delta = F(1, 2**m)
        winners = []
        for j in range(1, 16):
            E = 2**j
            M = 1
            while M < 8*E:
                M *= 2
            cap = h = 0
            failure = F(0)
            edges = M
            while edges > 1:
                n = 12*(7+m+2*h)
                cap += 3*n*edges
                failure += 320*E*F(1, edges)*F(1, 2**(n//12))
                h += 1
                edges //= 2
            assert 8*E <= M < 16*E and 2**h == M
            assert 0 < failure < 5*delta/8
            assert cap < 72*M*(9+m) < 1152*E*(9+m)

            first = E*(1-2*delta)/2
            second = F(E, 48)*(1-2*delta)*F(2*(m-1), 3)
            assert max(first, second) <= cap
            if (second > first) != (m == 64):
                misses.append(("expected", E, m))
            threshold = (E*E-1)*(F(2*(m-2), 3)+delta)
            hidden = -(-threshold//1)
            assert hidden-1 < threshold <= hidden
            if cap < hidden:
                winners.append(E)
            yield E, m, M, first, second, cap, hidden, int(cap < hidden)
        if not winners or winners[0] != guess:
            misses.append(("first crossing", m, winners[:1]))
        if winners:
            for j in range(1, 16):
                if 2**j > winners[0] and 2**j not in winners:
                    misses.append(("lost advantage", m, 2**j))


def wrap(x):
    return x-((x+F(1, 2))//1)


def midpoint(x, y):
    assert abs(wrap(x-y)) <= 2*ERR
    b = wrap(x+wrap(y-x)/2)
    assert abs(wrap(b-x)) <= ERR and abs(wrap(b-y)) <= ERR
    return b


def phase(M, a, k):
    increments = [a]+[(k-a)/(M-1)]*(M-1)
    points = list(accumulate(increments, initial=F(0)))
    assert points[-1] == k
    return points, M*sum(x*x for x in increments)


def rounded_sum(M, reports):
    total = 0
    size = 2
    while size <= M:
        for i in range(0, M, size):
            b, c = i+size//2, i+size
            x = reports(i, b)+reports(b, c)-reports(i, c)
            assert abs(wrap(x)) <= 3*ERR
            total += (x+F(1, 2))//1
        size *= 2
    return total


def stress(M):
    errors = (-ERR, F(0), ERR)
    for k, initial in ((1, F(1, M)), (-1, F(-1, M)), (0, 3*ERR-F(1, 16*M))):
        values, _ = phase(M, initial, k)

        def options(i, j):
            a = values[j]-values[i]
            choices = []
            for e in ((F(0),) if j-i == M else errors):
                b = wrap(a-e)
                q = a-e-b
                assert q.denominator == 1
                if j-i == 1:
                    assert q == 0
                choices.append((b, q))
            return choices

        length = M
        while length > 1:
            for i in range(0, M, length):
                mid, end = i+length//2, i+length
                triples = product(options(i, end), options(i, mid), options(mid, end))
                for (p, qp), (x, qx), (y, qy) in triples:
                    assert (x+y-p+F(1, 2))//1 == qp-qx-qy
            length //= 2
        assert rounded_sum(M, lambda i, j: wrap(values[j]-values[i])) == k
    if M >= 8:
        assert M*ERR >= 1
        assert rounded_sum(M, lambda i, j: ERR if j-i == 1 else 0) == 0


def forks(misses):
    for j in range(2, 9):
        M = 2**j
        c = 3*ERR+F(1, 6*M-8)
        d = 6*ERR-c
        basic, optimal = ((M*x)**2/(M-1) for x in (3*ERR, c))
        assert F(1, M) < d < 3*ERR < c < F(1, 2)
        assert 0 < basic < optimal < M
        zero, cost0 = phase(M, 3*ERR, 0)
        one, cost1 = phase(M, c, 0)
        two, cost2 = phase(M, -d, -1)
        assert cost0 == basic and cost1 == cost2 == optimal

        def boundary(i, k):
            return F(-1, 2) if (i, k) == (0, 1) else wrap(zero[k]-zero[i])

        def common(i, k):
            return midpoint(one[k]-one[i], two[k]-two[i])

        critical = rounded_sum(M, boundary)
        count = 0
        reports = {}
        for i in range(M):
            for k in range(M):
                if i != k:
                    reports[i, k] = common(i, k)
                    count += abs(wrap(one[k]-one[i]-two[k]+two[i])) == 2*ERR
        if count != 2:
            misses.append(("boundary pairs", M, count))
        alias1 = rounded_sum(M, common)
        alias2 = rounded_sum(M, lambda i, k: reports.get((i, k % M), F(0)))
        assert critical == alias1 == alias2 == -1
        stress(M)
        yield M, c, d, basic, optimal, critical, alias1, alias2, count


def write(filename, header, data):
    with (BASE/filename).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    misses = []
    check_constants()
    write("budgets.csv", "E m M hit entropy cap hidden saving", budgets(misses))
    write("forks.csv", "M c d E0 Estar boundary zero negative pairs", forks(misses))
    print("340 shot bounds and grid thresholds. Misses", misses)
