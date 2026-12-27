"""341. Exact binary decisions under the ordinary-target law."""
import csv
from fractions import Fraction as Q
import itertools
import math
from pathlib import Path


BASE = Path(__file__).resolve().parent
WIDTHS = (Q(1, 4), Q(1, 2), Q(3, 4))
CAPS = (1, 2, 4, 8, 12)


def chance(p, width):
    length = p*width
    total = 1 + 2*sum(1-j/length for j in range(1, int(length)+1))
    return Q(total, p)


def feedback(alpha, beta, cap):
    factors = [1-beta+beta*alpha**(-k) for k in range(cap+1)]
    failures = [(1-beta)**j for j in range(cap+1)]
    memo = {}

    def value(left, failed, lengths, greedy):
        key = left, failed, lengths, greedy
        if key in memo:
            return memo[key]
        if left == 0:
            ratio = failures[failed]*math.prod(factors[k] for k in lengths)
            result = max(Q(0), 1-ratio)
        else:
            if greedy:
                options = [lengths[-1] if lengths else 0]
            else:
                options = {0, *lengths}
            result = Q(0)
            for k in options:
                rest = list(lengths)
                if k:
                    rest.remove(k)
                yes = tuple(sorted(rest+[k+1]))
                no = tuple(rest)
                take = alpha*value(left-1, failed, yes, greedy)
                take += (1-alpha)*value(left-1, failed+1, no, greedy)
                result = max(result, take)
        memo[key] = result
        return result

    return (value(cap, 0, (), False), value(cap, 0, (), True),
            beta*cap*(1-alpha))


def partitions(total, least=1):
    if total == 0:
        yield ()
    for k in range(least, total+1):
        for rest in partitions(total-k, k):
            yield (k,)+rest


def binomial(n, probability):
    return [math.comb(n, j)*probability**j*(1-probability)**(n-j)
            for j in range(n+1)]


def menu(alpha, beta, cap):
    groups = {}

    def outcomes(k, count):
        if (k, count) not in groups:
            a = alpha**k
            b = beta+(1-beta)*a
            groups[k, count] = tuple(zip(binomial(count, a), binomial(count, b)))
        return groups[k, count]

    scores = {}
    for sizes in partitions(cap):
        cases = [outcomes(k, len(list(same))) for k, same in itertools.groupby(sizes)]
        gain = Q(0)
        for case in itertools.product(*cases):
            first = math.prod(f for f, _ in case)
            second = math.prod(s for _, s in case)
            gain += max(0, first-second)
        scores[sizes] = gain
    best = max(scores.values())
    winners = [s for s in scores if scores[s] == best]
    balanced = max(v for s, v in scores.items() if s[-1]-s[0] <= 1)
    return (best, balanced, scores[cap,], scores[(1,)*cap], len(winners),
            "+".join(map(str, min(winners))))


def run():
    with (BASE/"adaptive.csv").open("w", newline="") as adaptive, \
            (BASE/"fixed.csv").open("w", newline="") as fixed:
        a = csv.writer(adaptive, lineterminator="\n")
        b = csv.writer(fixed, lineterminator="\n")
        a.writerow("p L m alpha optimal simple upper".split())
        b.writerow("p L m optimal balanced one singletons winners first".split())
        for p in (11, 31, 101):
            for width in WIDTHS:
                beta = Q(1, p)
                alpha = chance(p, width)
                assert width <= alpha < 1
                assert alpha-width <= 1/(4*p*p*width)
                for m in CAPS:
                    free = feedback(alpha, beta, m)
                    ordered = menu(alpha, beta, m)
                    assert 0 <= free[1] <= free[0] <= free[2]
                    assert 0 <= ordered[1] <= ordered[0] <= free[0] <= 1
                    assert all(0 <= v <= ordered[1] for v in ordered[2:4])
                    assert ordered[2] == beta*(1-alpha**m)
                    if m == 1:
                        assert free[0] == free[1] == ordered[0]
                    a.writerow((p, width, m, alpha, *free))
                    b.writerow((p, width, m, *ordered))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
