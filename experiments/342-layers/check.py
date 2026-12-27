"""342. Independent checks with binomial weights and direct rates."""
import argparse
import csv
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path


def records(name, header):
    with Path(__file__).with_name(name).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == header.split()
        yield from rows


def verify_floor(pair, digit, places):
    lo, hi = pair
    assert digit <= lo*10**places <= hi*10**places < digit+1, (pair, digit)


def precise(pair):
    lo, hi = pair
    assert 0 <= (hi-lo)*10**30 < 1, ("Unresolved lag", pair)
    return pair


def smaller(x, y):
    if x[1] < y[0]:
        return True
    assert x[0] >= y[1], ("Unresolved comparison", x, y)
    return False


def difference(x, y):
    return x[0]-y[1], x[1]-y[0]


def magnitude(x):
    return max(0, x[0], -x[1]), max(x[1], -x[0])


class Camera:
    def __init__(self, limit, k, start=1):
        self.limit = limit
        self.k = k
        self.scale = u = 2**(224+6*limit.bit_length())
        count = k+start-1
        base = comb(2*count, count)
        current = base
        self.terms = []
        total_lo = total_hi = 0
        moments = [0]*k if k <= 16 else []
        for j in range(1, count+1):
            current, rem = divmod(current*(count-j+1), count+j)
            assert rem == 0
            if j < start:
                continue
            val = 2*current*(-1)**(j+1)
            if start == 2:
                val *= 1-j*j
            for r in range(len(moments)):
                moments[r] += val*j**(2*r)
            den = 2*j*j*base
            x, remainder = divmod(u*abs(val), den)
            y = x+int(remainder != 0)
            self.terms.append((j, val > 0, x, y))
            peak = Q(abs(val), 2*den) if j == start else self.peak
            if start == 1:
                assert abs(val)*peak.denominator <= peak.numerator*2*den
            self.peak = peak
            total_lo += x
            total_hi += y
        if moments:
            assert moments == [base]+[0]*(k-1)
        self.total = Q(total_lo, 2*u), Q(total_hi, 2*u)
        if start == 1:
            assert self.peak == Q(k, 2*k+2) and self.total[1] < 1

    def read(self, n, radius, adverse=False):
        u = self.scale
        lo = hi = size_lo = size_hi = 0
        down = up = 0
        if adverse:
            # Width 1/(4 M² √K) on each clock.
            scale2 = 16*self.limit**4*self.k
            down = isqrt(u*u//scale2)
            up = down+(down*down*scale2 != u*u)
        for j, positive, x, y in self.terms:
            target = (radius*radius+(j*n)**2)*u*u
            root = isqrt(target)
            a = x*radius*(root-radius*u)
            b = y*radius*(root+int(root*root < target)-radius*u)
            size_lo += a
            size_hi += b
            if positive:
                lo += a*(u-up)
                hi += b*(u-down)
            else:
                lo -= b*(u+up)
                hi -= a*(u+down)
        return ((Q(lo, u**3), Q(hi, u**3)),
                (Q(size_lo, u*u), Q(size_hi, u*u)))

    def ends(self, radius):
        low, _ = self.read(2, radius)
        top, amps = self.read(2*self.limit, radius)
        highest = precise(difference((self.limit**2,)*2, top))
        smallest = precise(difference((1, 1), low))
        spread = precise(difference(highest, smallest))
        return smallest, highest, spread, amps


HALF = (Q(1, 2),)*2
ONE = (1, 1)


def read_grid(camera, radius):
    m = camera.limit
    fields = [camera.read(j, radius)[0] for j in range(2*m+1)]
    top_row = [0]*(m+1)
    for b in range(1, m+1):
        left = 0
        for a in range(1, m+1):
            rate = difference(fields[b+a], fields[abs(b-a)])
            lag = precise(difference((a*b,)*2, rate))
            assert max(top_row[a], left) < lag[0]
            top_row[a] = left = lag[1]
            yield lag


def gain_control():
    camera = Camera(2, 1)
    assert camera.ends(1)[2][0] > 1
    for target, lag in zip((1, 2, 2, 4), read_grid(camera, 1)):
        x = tuple((23*error-13*target)/10 for error in lag)
        assert smaller(magnitude(x), HALF)


def verify_lags(details, misses):
    rows = records("lag.csv", "M R K min12 max12 shifted12 misses raw midpoint")
    gain_control()
    for m in (2, 3, 5, 8, 16, 32, 64):
        radius = 2*m
        previous = (m*m,)*2
        for k in (1, 2, 3, 4, 8, 16):
            row = list(map(int, next(rows)))
            assert row[:3] == [m, radius, k]
            values = list(read_grid(Camera(m, k), radius))
            other = list(read_grid(Camera(m, k, 2), radius))
            lo, hi = values[0], values[-1]
            gap = difference(hi, lo)
            assert smaller(hi, previous) and smaller(hi, other[-1])
            assert smaller(gap, difference(other[-1], other[0]))
            previous = hi
            for pair, field in zip((lo, hi, other[-1]), row[3:6]):
                verify_floor(pair, field, 12)
            offset = tuple((x+y)/2 for x, y in zip(lo, hi))
            failed = sum(not smaller(v, HALF) for v in values)
            rescored = sum(smaller(magnitude(difference(v, offset)), HALF) for v in values)
            raw = smaller(hi, HALF)
            corrected = smaller(gap, ONE)
            assert (failed == 0) == raw and (rescored == m*m) == corrected
            assert row[6:] == [failed, int(raw), int(corrected)]
            if details:
                print(*row)
            if k == 16:
                if raw != (m <= 3):
                    misses.append(f"M={m}, K=16 raw success was {raw}")
                if m >= 8 and corrected:
                    misses.append(f"M={m}, K=16 midpoint succeeded")
    assert next(rows, None) is None


def series(x):
    # Enclose log(x) by the series in v=1−1/x with an absolute tail.
    v = 1-Q(1)/x
    count = 192
    tail = abs(v)**(count+1)/(1-abs(v))
    assert tail < Q(1, 10**20)
    total = sum(v**j/j for j in range(1, count+1))
    return total-tail, total+tail


def atan(n):
    pos = sum(Q(1, (4*j+1)*n**(4*j+1)) for j in range(36))
    neg = sum(Q(1, (4*j+3)*n**(4*j+3)) for j in range(36))
    return pos-neg, pos-neg+Q(1, 145*n**145)


def narrow(bounds):
    unit = 2**88
    return Q(bounds[0]*unit//1, unit), Q(-(bounds[1]*-unit//1), unit)


def ln_pair(pair):
    return narrow((series(pair[0])[0], series(pair[1])[1]))


def transitions(details, misses):
    pi = narrow(tuple(4*(x+y) for x, y in zip(atan(2), atan(3))))
    two = narrow(series(2))
    assert series(Q(5, 4))[1]+pi[1]/2-atan(2)[0] < 2*two[0]
    assert series(Q(25, 16))[0]+Q(3, 2)*(pi[0]/4+atan(7)[0]) > 2*two[1]
    log_pi = ln_pair(pi)
    records_to_check = records("transition.csv", "m K design R b6 limit6 error6")
    last = {}
    for power in range(2, 7):
        m = 2**power
        count = 2**m
        cam = Camera(count, m*m)
        log_m_log2 = tuple(power*x+y for x, y in zip(two, ln_pair(two)))
        bounds = []
        radii = []
        for name, factor, index, ceiling in (("raw", 3, 1, HALF), ("midpoint", 2, 2, ONE)):
            row = next(records_to_check)
            assert row[:3] == [str(m), str(m*m), name] and len(row) == 7
            r = int(row[3])
            assert r > 1 and smaller(cam.ends(r)[index], ceiling)
            assert not smaller(cam.ends(r-1)[index], ceiling)
            b = tuple(pi[j]*Q(r, 2*count)-2*m*two[1-j]+log_m_log2[j]/2 for j in (0, 1))
            limit = tuple(factor*two[j]-log_pi[1-j]/2
                          + (2*two[j]/pi[1-j])**2 for j in (0, 1))
            err = difference(b, limit)
            for value, digit in zip((b, limit, err), row[4:]):
                verify_floor(value, int(digit), 6)
            if details:
                print(*row)
            radii.append(r)
            bounds.append(b)
            size = magnitude(err)
            if name in last and not smaller(size, last[name]):
                misses.append(f"m={m} {name} absolute error failed to decrease")
            if m == 64 and not smaller(size, (Q(1, 20),)*2):
                misses.append(f"m=64 {name} absolute error at least 0.05")
            last[name] = size
        assert radii[0] > radii[1]
        if not smaller(difference(*bounds), two):
            misses.append(f"m={m} gap at least log 2")
    assert next(records_to_check, None) is None


def costs(details, misses):
    rows = records("cost.csv", "m K R peak total9 e lag9 absolute9 raw9 midpoint9")
    totals = {}
    for m in (4, 8, 16, 32, 64):
        count = 1 << m
        for k in (m, m**2):
            camera = Camera(count, k)
            u = camera.scale
            r = isqrt(k*u*u)
            upper = r+(r*r < k*u*u)
            norm = (Q(count*count*r, u), Q(count*count*upper, u))
            if k in totals:
                assert max(totals[k][0], camera.total[0]) <= min(totals[k][1], camera.total[1])
            totals[k] = camera.total
            for radius in (m*count, 3*m*count//2):
                row = next(rows)
                assert tuple(map(int, row[:3])) == (m, k, radius) and len(row) == 10
                assert Q(row[3]) == camera.peak
                verify_floor(camera.total, int(row[4]), 9)
                low, high, spread, amplitude = camera.ends(radius)
                base = Q(2)**int(row[5])
                assert base <= high[0] <= high[1] < 2*base
                verify_floor(tuple(v/base for v in high), int(row[6]), 9)
                effect = (amplitude[0]/norm[1], amplitude[1]/norm[0])
                assert effect[0] > 0
                verify_floor(effect, int(row[7]), 9)
                shifted, _ = camera.read(2*count, radius, adverse=True)
                lag = precise(difference((count**2,)*2, shifted))
                shift = tuple((x+y)/2 for x, y in zip(low, high))
                previous = (0, 0)
                for j, cost in enumerate((high, tuple(x/2 for x in spread))):
                    valid = smaller(cost, HALF)
                    if valid:
                        clearance = difference(HALF, cost)
                        tolerance = (clearance[0]/effect[1], clearance[1]/effect[0])
                        current = lag if j == 0 else difference(lag, shift)
                        ok = smaller(magnitude(current), HALF)
                        assert ok == smaller((Q(1, 4),)*2, tolerance)
                    else:
                        tolerance = (0, 0)
                        ok = False
                    assert tolerance[0] >= previous[1]
                    verify_floor(tolerance, int(row[8+j]), 9)
                    previous = tolerance
                    if j == 0 and m >= 16:
                        expected = k != m or radius != m*count
                        if valid != expected:
                            misses.append(f"m={m} K={k} R={radius} raw success was {valid}")
                        if expected and not ok:
                            misses.append(f"m={m} K={k} R={radius} adverse clocks failed")
                if details:
                    print(*row)
    assert next(rows, None) is None
    last = (0, 0)
    for k, pair in sorted(totals.items()):
        if not smaller(last, pair):
            misses.append(f"K={k} total scaled time failed to increase")
        last = pair


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    misses = []
    verify_lags(args.details, misses)
    transitions(args.details, misses)
    costs(args.details, misses)
    print("342 checked 42 lag rows, 10 threshold radii, 20 clock budgets and the gain control")
    for miss in misses:
        print("Miss", miss)
    if not misses:
        print("All predictions held")
