"""342. Enclose signed wave rates using the rationalized dispersion law."""
import csv
from fractions import Fraction as Q
from math import isqrt, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
POWERS = (4, 8, 16, 32, 64)


def upward(x, y):
    return -(-x//y)


def weights(k, unit, shift):
    indices = range(1+shift, k+1+shift)
    lo = hi = 2*unit
    exact = []
    table = []
    for i, j in enumerate(indices):
        sign = (-1)**i
        if shift or k <= 16:
            w = Q(prod(h*h for h in indices if h != j),
                  prod(h*h-j*j for h in indices if h != j))
            assert sign*w > 0
            exact.append(w)
        if shift:
            lo = int(abs(w)*unit)
            hi = upward(abs(w.numerator)*unit, w.denominator)
        else:
            lo = lo*(k-j+1)//(k+j)
            hi = upward(hi*(k-j+1), k+j)
        if exact:
            assert lo <= abs(w)*unit <= hi
        table.append((j, sign, lo, hi))
    if exact:
        for p in range(k):
            assert sum(w*j**(2*p) for w, j in zip(exact, indices)) == int(p == 0)
    return table


class Design:
    def __init__(self, m, k, shift=0):
        self.m = m
        self.k = k
        self.u = 1 << (216+6*(m-1).bit_length())
        self.w = weights(k, self.u, shift)

    def evaluate(self, n, radius):
        # Sum the rates ν_{jn}/(4j²) with signed and absolute weights.
        u = self.u
        r = radius*u
        base = r*r
        step = (n*u)**2
        numerator = radius*step
        low = high = mass_lo = mass_hi = 0
        for j, sign, x, y in self.w:
            target = base+step*j*j
            root = isqrt(target)
            upper = root+(root*root != target)
            a = x*(numerator//(2*(r+upper)))
            b = y*upward(numerator, 2*(r+root))
            mass_lo += a
            mass_hi += b
            if sign > 0:
                low += a
                high += b
            else:
                low -= b
                high -= a
        scale = u*u
        assert 0 <= (high-low)*10**30*4 < scale
        return Q(low, scale), Q(high, scale), Q(mass_lo, scale), Q(mass_hi, scale)

    def diagonal(self, n, radius):
        a, b, x, y = self.evaluate(2*n, radius)
        return (n*n-b, n*n-a), (x, y)

    def thresholds(self, radius):
        big, amp = self.diagonal(self.m, radius)
        little, _ = self.diagonal(1, radius)
        return big, minus(big, little), amp

    def times(self):
        lo = hi = 0
        for j, _, x, y in self.w:
            lo += x//(4*j*j)
            hi += upward(y, 4*j*j)
        return Q(lo, self.u), Q(hi, self.u)


def minus(x, y):
    return x[0]-y[1], x[1]-y[0]


def below(x, target):
    if x[1] < target:
        return True
    assert x[0] >= target, ("Unsettled threshold", x, target)
    return False


def digits(x, places=9):
    lo, hi = [v*10**places//1 for v in x]
    assert lo == hi, ("Unsettled rounding", x, places)
    return lo


def pair_grid(design, radius):
    m = design.m
    values = [design.evaluate(n, radius)[:2] for n in range(2*m+1)]
    pairs = {}
    for a in range(1, m+1):
        for b in range(1, m+1):
            rate = minus(values[a+b], values[abs(a-b)])
            lo, hi = pairs[a, b] = a*b-rate[1], a*b-rate[0]
            assert lo > 0 and (hi-lo)*10**30 < 1
            if a > 1:
                assert pairs[a-1, b][1] < lo
            if b > 1:
                assert pairs[a, b-1][1] < lo
    return pairs


def small_rows():
    for m in (2, 3, 5, 8, 16, 32, 64):
        radius = 2*m
        previous = m*m
        for k in (1, 2, 3, 4, 8, 16):
            first = pair_grid(Design(m, k), radius)
            shift = pair_grid(Design(m, k, 1), radius)
            least, big = first[1, 1], first[m, m]
            delta = minus(big, least)
            other = shift[m, m]
            assert big[1] < min(previous, other[0])
            assert delta[1] < minus(other, shift[1, 1])[0]
            previous = big[0]
            raw = below(big, Q(1, 2))
            midpoint = below(delta, 1)
            bias = tuple((x+y)/2 for x, y in zip(big, least))
            errors = fixed = 0
            for lag in first.values():
                errors += not below(lag, Q(1, 2))
                lo, hi = minus(lag, bias)
                loss = (max(0, lo, -hi), max(hi, -lo))
                fixed += not below(loss, Q(1, 2))
            assert raw == (errors == 0) and midpoint == (fixed == 0)
            yield (m, radius, k, digits(least, 12), digits(big, 12), digits(other, 12),
                   errors, int(raw), int(midpoint))


def gain_test():
    grid = pair_grid(Design(2, 1), 1)
    assert minus(grid[2, 2], grid[1, 1])[0] > 1
    for (a, b), (lo, hi) in grid.items():
        gain = Q(23, 10)
        assert a*b-Q(1, 2) < gain*(a*b-hi) <= gain*(a*b-lo) < a*b+Q(1, 2)


def reduce_width(lo, hi):
    u = 10**27
    return Q(lo*u//1, u), Q(-(-hi*u//1), u)


def arctan(q):
    part = sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(64))
    return reduce_width(part, part+Q(1, 129*q**129))


def logarithm(x):
    v = Q(x-1, x+1)
    series = sum(2*v**j/j for j in range(1, 130, 2))
    tail = 2*abs(v)**131/(1-v*v)
    assert tail < Q(1, 10**20)
    return reduce_width(series-tail, series+tail)


def constants():
    pi = tuple(4*(u+v) for u, v in zip(arctan(2), arctan(3)))
    two = logarithm(2)
    assert logarithm(Q(5, 4))[1]+pi[1]/2-arctan(2)[0] < 2*two[0]
    assert logarithm(Q(25, 16))[0]+Q(3, 2)*(pi[0]/4+arctan(7)[0]) > 2*two[1]
    log_pi = tuple(logarithm(x)[i] for i, x in enumerate(pi))
    log_two = tuple(logarithm(x)[i] for i, x in enumerate(two))
    return pi, two, log_pi, log_two


def first_radius(design, adjusted):
    start = 0
    end = 2*design.m**2

    def works(r):
        if adjusted:
            return below(design.thresholds(r)[1], 1)
        return below(design.diagonal(design.m, r)[0], Q(1, 2))

    assert works(end)
    while end-start > 1:
        pivot = (start+end)//2
        if works(pivot):
            end = pivot
        else:
            start = pivot
    return end


def transitions():
    pi, two, log_pi, log_two = constants()
    for m in POWERS:
        design = Design(2**m, m*m)
        for i, name in enumerate(("raw", "midpoint")):
            radius = first_radius(design, i)
            b = tuple(pi[j]*radius/(2*design.m)-2*m*two[1-j]
                      + ((m.bit_length()-1)*two[j]+log_two[j])/2 for j in (0, 1))
            limit = tuple((3-i)*two[j]-log_pi[1-j]/2
                          + 4*(two[j]/pi[1-j])**2 for j in (0, 1))
            yield (m, m*m, name, radius, digits(b, 6), digits(limit, 6),
                   digits(minus(b, limit), 6))


def rescale(positive, denominator):
    return positive[0]/denominator[1], positive[1]/denominator[0]


def pricing():
    for m in POWERS:
        limit = 2**m
        for k in (m, m*m):
            design = Design(limit, k)
            top = Q(k, 2*(k+1))
            total = design.times()
            assert total[1] < 1
            v = isqrt(k*design.u**2)
            hi = v+(v*v != k*design.u**2)
            scale = (Q(limit*limit*v, design.u), Q(limit*limit*hi, design.u))
            for r in (limit*m, 3*limit*m//2):
                big, delta, amp = design.thresholds(r)
                assert big[0] > 0 and delta[0] > 0
                power = big[0].numerator.bit_length()-big[0].denominator.bit_length()
                if big[0] < Q(2)**power:
                    power -= 1
                mantissa = tuple(x/Q(2)**power for x in big)
                assert 1 <= mantissa[0] <= mantissa[1] < 2
                relative = rescale(amp, scale)
                fields = []
                for worst in (big, tuple(z/2 for z in delta)):
                    if below(worst, Q(1, 2)):
                        safe = rescale((Q(1, 2)-worst[1], Q(1, 2)-worst[0]), relative)
                        # Shifting against each sign costs a quarter
                        # of the normalized absolute sum in the top rate.
                        shifted = tuple(x+y/4 for x, y in zip(worst, relative))
                        passed = below(shifted, Q(1, 2))
                        assert (safe[0] > Q(1, 4)) if passed else (safe[1] <= Q(1, 4))
                    else:
                        safe = Q(0), Q(0)
                    fields.append(digits(safe))
                assert fields[1] >= fields[0]
                yield (m, k, r, top, digits(total), power, digits(mantissa),
                       digits(relative), *fields)


def save(name, columns, rows):
    with (HERE/name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(columns.split())
        table.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    gain_test()
    save("lag.csv", "M R K min12 max12 shifted12 misses raw midpoint", small_rows())
    save("transition.csv", "m K design R b6 limit6 error6", transitions())
    save("cost.csv", "m K R peak total9 e lag9 absolute9 raw9 midpoint9", pricing())
