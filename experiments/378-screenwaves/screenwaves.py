"""378. Generate exact masks and screen 72-block waves at time 7π."""
import csv
from contextlib import contextmanager
from fractions import Fraction as F
from math import ceil, floor, isfinite, isqrt
import os
from pathlib import Path
import signal
import subprocess


BASE = Path(__file__).resolve().parent
CONTROL = "000100100101001010010010010001000010001000010000100000000000000010000001"
NAME = "particle-numbers-378-screenwaves-solve"
STRENGTHS = (6, 5, 4, 3)


class Interval:
    def __init__(self, low, high):
        assert low <= high
        self.low, self.high = low, high

    def __add__(self, y):
        y = interval(y)
        return Interval(self.low+y.low, self.high+y.high)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.high, -self.low)

    def __sub__(self, y):
        return self+(-y)

    def __rsub__(self, y):
        return -self+y

    def __mul__(self, y):
        y = interval(y)
        parts = [a*b for a in (self.low, self.high) for b in (y.low, y.high)]
        return Interval(min(parts)//S, -((-max(parts))//S))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = interval(y)
        assert y.low > 0
        return self*Interval(S*S//y.high, -((-S*S)//y.low))

    def cutoff(self):
        k = self.low//S
        if k*S < self.low <= self.high < (k+1)*S:
            return k
        raise ArithmeticError("uncertain floor")


def interval(x):
    if isinstance(x, Interval):
        return x
    return Interval(floor(x*S), ceil(x*S))


def atan(q):
    n = S.bit_length()
    odd = 2*n+1
    x = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(n))
    y = x+F((-1)**n, odd*q**odd)
    return Interval(floor(min(x, y)*S), ceil(max(x, y)*S))


def square_root(x):
    k = isqrt(x*S*S)
    assert k*k < x*S*S < (k+1)**2
    return Interval(k, k+1)


def multiply(z, w):
    x, y = z
    a, b = w
    return x*a-y*b, x*b+y*a


def four_words():
    def difference(t):
        return 16*S*t**3-3*(3*S*S-t*t)**2

    left, right = S//2, S
    while right > left+1:
        mid = (left+right)//2
        if difference(mid) < 0:
            left = mid
        else:
            right = mid
    assert difference(left) < 0 < difference(right) and 10*left > 9*S
    pi = 16*atan(5)-4*atan(239)
    assert 3*S < pi.low and pi.high < 4*S
    assert (12*(pi/2-interval(F(2, 19)))/pi-F(1, 6)).cutoff() == 5
    assert 6-F(1, 6) < 6 and 2+3*5 == 17
    t = Interval(left, right)
    angle = (1-t*t)/(1+t*t), 2*t/(1+t*t)

    def coefficient(factor, arg):
        a, b = 2+arg[0], arg[1]
        norm = a*a+b*b
        return multiply(factor, (a/norm, b/norm))

    first = coefficient((0, -2), angle)
    second = coefficient((1, 0), multiply(angle, angle))
    u, v = square_root(6), square_root(2)
    step = (u+v)/4, (u-v)/4
    z = interval(1), interval(0)
    inside = []
    for j in range(1, 24):
        z = multiply(z, step)
        w = multiply(z, z)
        a = multiply(first, (z[0]-1, z[1]))[1]
        b = multiply(second, (w[0]-1, w[1]))[1]
        inside.append(interval(F(j, 2))+3*(a+b/2)/pi)
    result = []
    for l in range(4):
        floors = [0]+[(x+F(l, 4)).cutoff() for x in inside]+[12]
        bits = [b-a for a, b in zip(floors, floors[1:])]
        assert set(bits) == {0, 1} and sum(bits) == 12
        result.append("".join(map(str, bits)))
    return result


def translate(bits, d, sign):
    marks = [0]*72
    for j, bit in enumerate(bits):
        for offset in (0, 1, d):
            marks[(3*j+sign*offset) % 72] += int(bit)
    assert max(marks) == 1 and sum(marks) == 36
    return "".join(map(str, marks))


def observation(c, d):
    def rotations(text):
        n = int(text[::-1], 2)
        return [(n >> j) | ((n & ((1 << j)-1)) << (72-j)) for j in range(72)]

    x, y = rotations(c), rotations(d)
    all_bits = (1 << 72)-1
    best = None
    for i in range(72):
        for a, b in ((x[0], y[0]), (all_bits ^ x[0], all_bits ^ y[0])):
            assert (a & x[i]).bit_count() == (b & y[i]).bit_count()
            assert (a & ~x[i]).bit_count() == (b & ~y[i]).bit_count()
        for j in range(72):
            delta = (x[0] & x[i] & x[j]).bit_count()-(y[0] & y[i] & y[j]).bit_count()
            if best is None or abs(delta) > abs(best[2]):
                best = i, j, delta
    gap = abs(best[2])
    return [*best, F(1, 2)+F(gap, 36), F(1, 2)+F(gap, 72)]


def masks(misses):
    global S
    for bits in (192, 384, 768):
        S = 1 << bits
        try:
            words = four_words()
            break
        except ArithmeticError as why:
            print("unresolved at", bits, "bits", why)
    else:
        raise SystemExit("Unresolved masks.")
    shape = [0, 0, 0, 10, -15, 6]
    avg = sum(F(v, j+1) for j, v in enumerate(shape))
    square = sum(F(v*w, i+j+1) for i, v in enumerate(shape) for j, w in enumerate(shape))
    assert avg == F(1, 2) and square == F(181, 462)
    assert (64*square-16*avg)/4+1 == 16*square-1
    output = []
    for l, word in enumerate(words):
        for d in (17, 14, 20):
            number = len(output)+1
            c, other = translate(word, d, 1), translate(word, d, -1)
            shift = int(other in c+c)
            flip = int(other in (c+c)[::-1])
            data = observation(c, other)
            output.append([number, l, d, word, c, other, shift, flip, *data])
            if shift or flip:
                misses.append(("symmetry", number))
            if data[-2] <= F(55, 100):
                misses.append(("three movies", number))
    assert len(output) == 12
    return output


@contextmanager
def solver():
    path = Path.cwd()/NAME
    signals = (signal.SIGINT, signal.SIGTERM, signal.SIGHUP)
    previous = {s: signal.getsignal(s) for s in signals}
    pending = []

    def interrupt(sig, frame):
        # Let the compiler finish and reap any children before unlinking.
        pending.append(sig)

    def check_interrupt():
        if pending:
            raise SystemExit(128+pending[0])

    def run(*args, **options):
        check_interrupt()
        result = subprocess.run(args, check=True, **options)
        check_interrupt()
        return result

    owned = False
    original = signal.pthread_sigmask(signal.SIG_BLOCK, signals)
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o700)
        owned = True
        os.close(fd)
        for sig in signals:
            signal.signal(sig, interrupt)
        signal.pthread_sigmask(signal.SIG_SETMASK, original)
        run(os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-pipe",
            BASE/"waves.cpp", "-o", path)
        yield lambda phase, **options: run(path, phase, **options)
    finally:
        signal.pthread_sigmask(signal.SIG_BLOCK, signals)
        try:
            if owned:
                path.unlink(missing_ok=True)
        finally:
            for sig, handler in previous.items():
                signal.signal(sig, handler)
            signal.pthread_sigmask(signal.SIG_SETMASK, original)
    check_interrupt()


def measurements(solve, phase, inputs):
    data = "".join(f"{code} {word}\n" for code, word in inputs)
    lines = solve(phase, input=data, text=True, stdout=subprocess.PIPE).stdout.splitlines()
    count = 2 if phase == "screen" else 4
    assert len(lines) == len(inputs)*count
    result = []
    for line in lines:
        w, r, e, d = line.split()
        r, e, d = float(r), float(e), float(d)
        assert all(map(isfinite, (r, e, d))) and r > 1e-6 and min(e, d) >= 0
        result.append((int(w), r, e, d))
    # Pair consecutive waves and put the label after the method and resolution.
    return [[result[k+j+label*count] for j in range(count) for label in (0, 1)]
            for k in range(0, len(result), 2*count)]


def clear(v):
    return v[1] > .80 and v[2] < .90


def target(w):
    return sorted(map(abs, w)) == [0, 1]


def grade(mask, data):
    if mask[6] or mask[7]:
        return 6
    w = [v[0] for v in data]
    if target(w[2:]):
        if w[:2] == w[2:] and all(map(clear, data)):
            return 1
        if all(map(clear, data[2:])):
            return 2
        return 3
    return 4 if w[2] != w[3] else 5


def search(solve, pairs, misses):
    launches = [(mask, a) for mask in pairs for a in STRENGTHS]
    waves = [(a, word) for mask, a in launches for word in mask[4:6]]
    initial = measurements(solve, "screen", waves)
    cases = range(1, 49)
    tiers = {i: grade(launches[i-1][0], initial[i-1]) for i in cases}
    order = sorted(cases, key=lambda i: (tiers[i], i))
    screen = []
    for i in cases:
        mask, a = launches[i-1]
        for j, v in enumerate(initial[i-1]):
            screen.append([i, mask[0], a, (8, 16)[j//2], j % 2,
                           *v[:3], tiers[i], 1+order.index(i)])
    assert len(screen) == 192
    if [v[0] for v in initial[0][2:]] != [0, -1]:
        misses.append(("original counts", 1))
    if tiers[order[3]] != 1:
        misses.append(("fewer than four in tier 1",))

    chosen = [0, *order[:4]]
    waves = [(-1, CONTROL), (-2, CONTROL)]
    for i in chosen[1:]:
        mask, a = launches[i-1]
        waves += [(a, word) for word in mask[4:6]]
    refined = measurements(solve, "refine", waves)
    detail, passed = [], []
    for rank, i in enumerate(chosen):
        data = refined[rank]
        w = [v[0] for v in data]
        every_clear = all(map(clear, data))
        if i == 0:
            assert w == [0, -1]*4
            flag = 0
            for j, v in enumerate(data):
                if not clear(v):
                    misses.append(("control clarity", j))
        else:
            flag = int(tiers[i] != 6 and w == w[:2]*4 and target(w[:2])
                       and every_clear and max(v[3] for v in data[-2:]) < .05)
            if flag:
                passed.append(i)
            if tiers[i] == 1 and w != [v[0] for v in initial[i-1][2:]]*4:
                misses.append(("tier 1 counts", i))
            for label in (0, 1):
                if data[6+label][3] >= data[4+label][3]:
                    misses.append(("decreasing discrepancy", i, label))
        for j, v in enumerate(data):
            detail.append([rank, i, "DZ"[j//4], (32, 64)[j//2 % 2], j % 2, *v, flag])
    assert len(detail) == 40
    if not passed:
        misses.append(("no candidate",))
    print("Refined cases", chosen, "passing candidates in order", passed)
    return screen, detail


def save(name, columns, rows):
    with (BASE/name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        for row in rows:
            writer.writerow([format(v, ".17g") if isinstance(v, float) else v for v in row])


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    misses = []
    pairs = masks(misses)
    with solver() as solve:
        screen, detail = search(solve, pairs, misses)
    save("masks.csv", "pair l d bits C D shift flip i j delta movies points", pairs)
    save("screen.csv", "case pair a q label winding radius energy tier rank", screen)
    save("refine.csv", "rank case method q label winding radius energy difference candidate", detail)
    print("378 checked 12 masks, 192 coarse and 40 refined measurements")
    print("Forecast misses", len(misses), misses)


if __name__ == "__main__":
    main()
