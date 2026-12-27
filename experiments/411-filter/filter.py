"""411. Exact comparison of a stored mask with a repeated convolution."""
import csv
from fractions import Fraction as F
from itertools import product
from math import ceil, factorial, floor
from pathlib import Path


BASE = Path(__file__).resolve().parent
SIZES = (4, 7, 8, 10)
PRIMES = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41,
          43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97}
GRID = 10**11


def reference(m):
    n = m*m
    r = (n+1)//2
    h = [0]*(4*n+1)
    for a, b, c, d in product(range(-m, m+1), repeat=4):
        h[a*a+b*b+c*c+d*d] += 1
    for i, j in product(range(r), repeat=2):
        h[1+2*i+2*j] -= 16
    h[2] -= 24
    cap = (2*m+1)**4 + 16*r*r + 24
    assert sum(map(abs, h)) <= cap and h[1] == -8
    gains = [1-F(b, cap)**2 for b in h[1:n+1]]
    chosen = set()
    for k, gain in enumerate(gains, 1):
        assert 0 <= gain <= 1
        if abs(h[k]) < 4:
            assert gain == 1 and k in PRIMES
            chosen.add(k)
        else:
            assert k not in PRIMES and (k == 1 or h[k] >= 24)
            assert gain <= gains[0]
    return cap, chosen


def log_bounds(v):
    partial = sum(v**k/k for k in range(1, 145))
    return partial, partial + v**145/(145*(1-v))


def power(base, p):
    scale = 1 << 160

    def multiply(x, y):
        return x[0]*y[0]//scale, -(-x[1]*y[1]//scale)

    z = floor(scale*base), ceil(scale*base)
    out = scale, scale
    while p:
        if p % 2:
            out = multiply(out, z)
        p //= 2
        z = multiply(z, z)
    return F(out[0], scale), F(out[1], scale)


def repetitions(cap):
    v = F(64, cap**2)
    lower, upper = log_bounds(v)
    a, b = log_bounds(F(1, 2))
    p = ceil(b/lower)
    assert (p-1)*upper < a <= b <= p*lower
    alpha = power(1-v, p)
    assert power(1-v, p-1)[0] > F(1, 2) >= alpha[1]
    assert alpha[0] > (1-v)/2 > F(49, 100)
    return p, alpha


def bits(cost):
    b = (cost-1).bit_length()
    assert 2**(b-1) < cost <= 2**b
    return b


def lit(amplitude):
    return (amplitude-F(1, 32))**2-F(1, 64) > F(9, 16)**2


def dark(amplitude):
    return (amplitude+F(1, 32))**2+F(1, 64) < F(9, 16)**2


def reshape(size, chosen, alpha):
    a = F(1, 3)
    j = 4*size
    peak = (1-a*a)/(1-a**j)
    assert peak*alpha[0] > a
    primes, others = [], []
    for n in range(1, size+1):
        amplitudes = {}
        for k in range(1, size+1):
            value = peak*a**((k-n) % j)
            if k == n-1:
                value -= a
            amplitudes[k] = abs(value)
        side = max(v for k, v in amplitudes.items() if k != n)
        assert amplitudes[n] == peak and side <= a < peak
        assert lit(peak) and dark(side)
        masked = max(amplitudes[k] for k in chosen)
        if n in PRIMES:
            assert masked == peak and lit(masked)
            primes.append(masked)
        else:
            assert dark(masked) and dark(peak*alpha[1])
            others.append(masked)
    # The gain at one is maximal among nonprimes. All side channels
    # are below even its lower bound times the central amplitude.
    scale = 10**9
    repeated = floor(peak*alpha[0]*scale)
    assert repeated == floor(peak*alpha[1]*scale)
    return floor(min(primes)*scale), floor(max(others)*scale), repeated


def costs(m):
    size = m*m
    j = 4*size
    cap, chosen = reference(m)
    p, alpha = repetitions(cap)
    assert F(7, 11)-F(10, 3*j*j) > F(635, 1000)
    assert 1/(2-F(10, j*j)) < F(501, 1000)
    assert F(3, 8)/(1-F(16, 5)**2*F(10, 6*j*j)) < F(38, 100)
    assert lit(F(635, 1000)) and dark(F(501, 1000))
    assert F(3, 512)+F(3, 128) < F(1, 32)
    return (m, size, j, cap, len(chosen), p, j*size, 2*p*j*j,
            bits(1024*(size+1)), bits(512*p), bits(128*p),
            *reshape(size, chosen, alpha))


def outward(low, high):
    scale = 1 << 150
    return F(floor(scale*low), scale), F(ceil(scale*high), scale)


def pi_bounds():
    def angle(q):
        value = sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(128))
        return value, value+F(1, 257*q**257)

    a, b = angle(5)
    c, d = angle(239)
    return outward(16*a-4*d, 16*b-4*c)


def trig(arg, cosine=False):
    lo, hi = arg
    x = (lo+hi)/2
    coefficients = (1, 0, -1, 0) if cosine else (0, 1, 0, -1)
    # Horner evaluation of the degree 48 Taylor polynomial.
    num, den = coefficients[0], 1
    for degree in range(48, 0, -1):
        den *= degree*x.denominator
        num = num*x.numerator+coefficients[(degree-1) % 4]*den
    mid = F(num, den)
    error = x**49/factorial(49)+(hi-lo)/2
    return outward(mid-error, mid+error)


def sign(pi, j, kind, index):
    d = F(index, GRID)

    def angle(multiplier):
        return tuple(v*multiplier for v in pi)

    t = angle(d/2)
    sine = trig(t)
    wl, wh = sine[0]/t[1], sine[1]/t[0]
    assert 0 < wl <= wh
    dl = dh = d/(1+d)
    if kind != 'continuous':
        x = angle(d/j)
        s = trig(x)
        assert s[0] > 0
        if kind == 'sufficient':
            sy = trig(angle((1+d)/j))
            assert sy[0] > 0
            dl, dh = s[0]/sy[1], s[1]/sy[0]
            wl -= x[1]**2/3
            wh -= x[0]**2/3
        else:
            assert kind == 'necessary'
            c = trig(x, cosine=True)
            assert c[0] > 0
            wl *= x[0]*c[0]/s[1]
            wh *= x[1]*c[1]/s[0]
    if wl > dh:
        return 1
    if wh < dl:
        return -1
    raise SystemExit(f"Unresolved root sign at {j} {kind} {index}")


def root(pi, j, kind):
    left, right = GRID, GRID*6//5
    assert sign(pi, j, kind, left) > 0 > sign(pi, j, kind, right)
    while right-left > 1:
        mid = (right+left)//2
        if sign(pi, j, kind, mid) > 0:
            left = mid
        else:
            right = mid
    return left, right


def limits(pi, m):
    j = 4*m*m
    d = root(pi, j, 'continuous')
    a = root(pi, j, 'sufficient')
    b = root(pi, j, 'necessary')
    assert GRID < a[0] and a[1] < b[0] and b[1] < d[0] and d[1] < 6*GRID//5
    return m, j, *d, *a, *b


def save(name, header, rows):
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    pi = pi_bounds()
    assert F(314, 100) < pi[0] < pi[1] < F(22, 7)
    resources = [costs(m) for m in SIZES]
    speeds = [limits(pi, m) for m in SIZES]
    save("costs.csv", "M N J C selected repeats bank_products convolution_products "
         "position_bits reference_bits pass_bits prime_floor explicit_floor repeated_floor",
         resources)
    save("limits.csv", "M J d_lo d_hi a_lo a_hi b_lo b_hi", speeds)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
