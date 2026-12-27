"""341. Compare the joint probability masses of the two binary labels."""
import argparse
import csv
from fractions import Fraction as Q
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent


class Score:
    def __init__(self):
        self.hits = 0
        self.misses = []
        self.unresolved = []

    def test(self, key, name, agreed, passed):
        if not agreed:
            self.unresolved.append((key, name))
        elif passed:
            self.hits += 1
        else:
            self.misses.append((key, name))


def table(name, columns):
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == columns.split()
        return iter(list(reader))


def ordinary(p, width):
    # Put the first interval at [0,length] in units of 1/period turns.
    length = width.numerator*p
    period = width.denominator*p
    shared = 0
    for j in range(p):
        for left in (j*width.denominator, j*width.denominator-period):
            shared += max(0, min(length, left+length)-max(0, left))
    alpha = Q(shared, p*length)
    rem = (width*p) % 1
    assert alpha-width == rem*(1-rem)/(p*p*width)
    assert width <= alpha < 1 and alpha-width <= 1/(4*p*p*width)
    return alpha


def adaptive(p, alpha, m):
    u, d = alpha.numerator, alpha.denominator
    v = d-u
    total = (p*d)**m
    success = [d**j+(p-1)*u**j for j in range(m+1)]
    memo = {}

    def common(depth, fails, counts):
        # counts[k] targets carry k consecutive yes responses, including fresh at k=0.
        key = depth, fails, counts
        if key in memo:
            return memo[key]
        if depth == m:
            yes = m-fails
            spent = yes-sum(k*n for k, n in enumerate(counts))
            assert spent >= 0 and sum(counts) == m-fails
            a = p**m*u**yes*v**fails
            b = p**counts[0]*((p-1)*v)**fails*u**spent
            for k, n in enumerate(counts):
                if k and n:
                    b *= success[k]**n
            result = min(a, b)
        else:
            options = []
            for k, n in enumerate(counts):
                if n == 0:
                    continue
                nxt = list(counts)
                nxt[k] -= 1
                no = common(depth+1, fails+1, tuple(nxt))
                nxt[k+1] += 1
                yes = common(depth+1, fails, tuple(nxt))
                options.append(no+yes)
            result = min(options)
        memo[key] = result
        return result

    best = 1-Q(common(0, 0, (m,)+(0,)*m), total)
    # Last streak R=m and no failures. Otherwise choose earlier failure positions.
    shared = min((p*u)**m, p**(m-1)*success[m])
    paths = 1
    for r in range(m):
        for f in range(1, m-r+1):
            n = math.comb(m-r-1, f-1)
            paths += n
            a = p**m*u**(m-f)*v**f
            b = p**(m-f)*((p-1)*v)**f*u**(m-f-r)
            if r:
                b = (b//p)*success[r]
            shared += n*min(a, b)
    assert paths == 2**m
    return best, 1-Q(shared, total), m*(1-alpha)/p


def multisets(left, high):
    if not left:
        yield ()
    elif high:
        for count in range(left//high+1):
            for shorter in multisets(left-count*high, high-1):
                yield shorter+(high,)*count


def fixed(p, alpha, m):
    u, d = alpha.numerator, alpha.denominator
    outcomes = {}
    for k in range(1, m+1):
        all_yes = u**k
        at_least_one_no = d**k-all_yes
        outcomes[k] = ((p*at_least_one_no, (p-1)*at_least_one_no),
                       (p*all_yes, d**k+(p-1)*all_yes))
    results = []
    for sizes in multisets(m, m):
        assert sum(sizes) == m and sizes == tuple(sorted(sizes))
        overlap = 0
        for mask in range(1 << len(sizes)):
            a = b = 1
            for i, k in enumerate(sizes):
                x, y = outcomes[k][(mask >> i) & 1]
                a *= x
                b *= y
            overlap += min(a, b)
        tv = 1-Q(overlap, p**len(sizes)*d**m)
        results.append((tv, sizes))
    assert len(results) == {1: 1, 2: 2, 4: 5, 8: 22, 12: 77}[m]
    assert len(dict((s, t) for t, s in results)) == len(results)
    best = max(results)[0]
    balanced = max(t for t, s in results if max(s) <= min(s)+1)
    one = next(t for t, s in results if len(s) == 1)
    singles = next(t for t, s in results if len(s) == m)
    winners = sorted(s for t, s in results if t == best)
    return best, balanced, one, singles, len(winners), "+".join(map(str, winners[0]))


def check(details):
    score = Score()
    stored_a = table("adaptive.csv", "p L m alpha optimal simple upper")
    stored_f = table("fixed.csv", "p L m optimal balanced one singletons winners first")
    if details:
        print("p L m  TV with feedback, fixed, balanced   first winning partition, number tied")
    for p in [11, 31, 101]:
        for width in [Q(1, 4), Q(1, 2), Q(3, 4)]:
            alpha = ordinary(p, width)
            for m in [1, 2, 4, 8, 12]:
                key = p, str(width), m
                a = adaptive(p, alpha, m)
                f = fixed(p, alpha, m)
                ok_a = next(stored_a) == list(map(str, (*key, alpha, *a)))
                ok_f = next(stored_f) == list(map(str, (*key, *f)))
                assert 0 <= a[1] <= a[0] <= min(1, a[2])
                assert 0 <= f[2] <= f[1] <= f[0] <= a[0]
                assert 0 <= f[3] <= f[1]
                assert f[2] == (1-alpha**m)/p
                if m == 1:
                    assert f[0] == a[0] == a[1]
                score.test(key, "adaptive fields", ok_a, True)
                score.test(key, "fixed fields", ok_f, True)
                score.test(key, "stay until no", ok_a, a[0] == a[1])
                if m >= 4:
                    score.test(key, "strict gain", ok_a and ok_f, a[0] > f[0])
                    score.test(key, "balanced sizes", ok_f, f[0] == f[1])
                elif m == 2:
                    score.test(key, "two readings", ok_a and ok_f,
                               (a[0] > f[0]) == (width == Q(1, 4)))
                if details:
                    print(*key, *(f"{float(x):.8f}" for x in [a[0], f[0], f[1]]),
                          f[5], f[4])
    assert next(stored_a, None) is None and next(stored_f, None) is None
    print("341 checked 45 adaptive and 45 fixed binary models.")
    print("Hits", score.hits)
    print("Misses", len(score.misses), score.misses)
    print("Unresolved", len(score.unresolved), score.unresolved)
    if score.unresolved:
        raise SystemExit("Resolve the open comparisons before interpreting them")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
