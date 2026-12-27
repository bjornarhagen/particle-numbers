"""450. Propagate a band-limited impulse, then scan the two complex signals."""
import csv
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**448
ERR = W >> 40
J = 400
RADII = (0, 1, 64, 256, 1024, 2048, 4096, 8192, 16384, 65536, 131072, 2097152)


def pi():
    def bounds(k):
        low = sum(F((-1)**i, (2*i+1)*k**(2*i+1)) for i in range(128))
        return low, low+F(1, 257*k**257)

    a, b = bounds(5)
    c, d = bounds(239)
    lo = (16*a-4*d)*W // 1
    assert (16*b-4*c)*W // 1 == lo
    assert W*7**225 < factorial(225)
    return lo


PI = pi()


def frequency(k, radius):
    if not radius:
        return k*k*W
    return isqrt((2*radius*W)**2*(radius**2+k*k))-2*radius**2*W


def step(h):
    """Rotation by h/(W*J) turns. Taylor terms include the factorial."""
    x = 2*PI*(h % (J*W)) // (J*W)
    assert 0 <= x < 7*W
    c, s = a, b = W, 0
    for k in range(1, 225):
        a, b = -b*x//(W*k), a*x//(W*k)
        c += a
        s += b
        if not (a or b):
            break
    return c, s


def product(v, w):
    a, b = v
    c, d = w
    return (a*c-b*d)//W, (a*d+b*c)//W


def pulse(radius):
    rates = [frequency(k, radius) for k in range(11)]
    turns = [step(-rate) for rate in rates]
    modes = [(W, 0)]*11
    trace = []
    for _ in range(J):
        # The +k and -k waves agree here. Include zero once.
        x = y = dx = dy = 0
        for (a, b), rate in zip(modes[1:], rates[1:]):
            x += 2*a
            y += 2*b
            dx += 2*rate*a
            dy += 2*rate*b
        p = (W+x, y)
        square = product(p, p)
        gain = product(product(square, p), (dx//W, dy//W))
        trace.append((product(square, square), (4*gain[0], 4*gain[1])))
        modes = [product(z, w) for z, w in zip(modes, turns)]
    assert trace[0][0] == (21**4*W, 0)
    return trace


def scan(trace, rate):
    phase = W, 0
    turn = step(rate)
    a = b = c = d = 0
    for signal, gain in trace:
        x, y = product(phase, signal)
        a += x
        b += y
        x, y = product(phase, gain)
        c += x
        d += y
        phase = product(phase, turn)
    return a//J, b//J, c//J, d//J


def length(x, y, error):
    value = isqrt(x*x+y*y)
    return max(0, value-2*error), value+2*error+1


def detector(a, b, c, d):
    x, X = length(a, b, ERR)
    y, Y = length(a+c, b+d, 2*ERR)
    lo, hi = x*x-8*W*Y, X*X-8*W*y
    if X < 4*W or lo > 4*W*X or hi < -4*W*X:
        return 0
    if x >= 4*W and -4*W*x <= lo and hi <= 4*W*x:
        return 1
    return -1


def display(z):
    unit = W >> 16
    a = (z+unit//2-ERR)//unit
    assert a == (z+unit//2+ERR)//unit, "rounding interval straddles a cell edge"
    return a


def save(name, labels, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(labels.split())
        out.writerows(rows)


def main():
    a = F(21**4*10**4, (2**21)**2)
    assert 7*a < 4 and 7*a+8*3501*a/(8-7*a) < 2
    primes = set(range(2, 101))
    for p in range(2, 11):
        primes.difference_update(range(p*p, 101, p))
    tests, controls, misses = [], [], []
    limits = {}
    for moving, r in [(0, k) for k in RADII]+[(1, 0), (1, 1)]:
        trace = pulse(r)
        last = 10 if moving and not r else 100
        lost, extra, unresolved = [], [], []
        for n in range(1, last+1):
            values = scan(trace, frequency(n, r) if moving else n*W)
            x, y, z, w = values
            call = detector(*values)
            if not r:
                h = n*n if moving else n
                exact = 8*sum(i for i in range(1, h+1) if h % i == 0 and i % 4)
                assert all(abs(q-k*W) <= ERR for q, k in
                           zip(values, (exact, 0, h*exact, 0)))
                if n in (15, 23):
                    assert exact == 192
                if moving and call != 0:
                    misses.append(("moving square", n))
            if not moving and n == 2 and r in (65536, 131072):
                limits[r] = length(z-2*x, w-2*y, 3*ERR)
            truth = int(n in primes)
            if call == -1:
                unresolved.append(n)
            elif call != truth:
                (lost if truth else extra).append(n)
            tests.append((moving, r, n, *map(display, values), truth, call))
        controls.append((moving, r, last, len(lost), len(extra), len(unresolved)))
        if unresolved:
            misses.append(("open", moving, r, unresolved))
        if r == 1:
            if 2*len(lost) < len(primes):
                misses.append(("half", moving))
            if 97 not in lost:
                misses.append(("97", moving))
        if not moving:
            if r == 4096 and 2 not in lost:
                misses.append(("two", r))
            if not unresolved and bool(lost or extra) != (0 < r < 8192):
                misses.append(("any errors", r))
        print("450", *controls[-1])
    lo, hi = limits[65536]
    small, large = limits[131072]
    if not (399*large < 100*lo and 100*hi < 401*small):
        misses.append("quartering")
    assert len(tests) == 1310 and len(controls) == 14
    save("tests.csv", "moving R n realA imagA realB imagB prime call", tests)
    save("controls.csv", "moving R inputs missed_primes wrong_primes open", controls)
    print("450 missed predictions", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
