"""347. Write supplied labels into the angles of shifted movies."""
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


U = 1 << 192
ANGLE = 20*U
FAMILIES = ("prime", "square", "switch", "blocks")


def root(k):
    rad = (1+k*k)*U*U
    r = isqrt(rad)
    return r, r+(r*r != rad)


G = [root(k)[0]-U for k in range(514)]


def digits(x, scale=1):
    a, b = x
    assert a <= b and scale > 0
    low = a*10**9//scale
    assert low == b*10**9//scale, ("Unresolved rounding", x, scale)
    return low


def below(x, bound):
    if x[1] < bound:
        return True
    assert x[0] >= bound, ("Unresolved threshold", x, bound)
    return False


def magnitude(x, radius):
    return max(0, abs(x)-radius), abs(x)+radius


def residual_control():
    # 5r = 5e - 6 times the second difference of g.
    r = []
    for k in range(5):
        center = 5*(U+G[k]-k*U)-6*(G[k+1]+G[abs(k-1)]-2*G[k])
        r.append(center)
    assert r[1]+29 < 0 < r[0]-29 and r[0]+58 < r[2] < r[3]-58
    assert 0 < r[4]-29 and r[4]+58 < r[3]
    v = r[0]-2*r[1]+2*r[3]
    assert v+145 < 2*U
    return digits((v-145, v+145), ANGLE)


def family(m, name):
    if name == "prime":
        sieve = [1]*(m+2)
        for p in range(2, isqrt(m+1)+1):
            if sieve[p]:
                for j in range(p*p, m+2, p):
                    sieve[j] = 0
        return sieve[2:]
    if name == "square":
        squares = {k*k for k in range(2, isqrt(m+1)+1)}
        return [int(n in squares) for n in range(2, m+2)]
    if name == "switch":
        return [0]*(m//2)+[1, 0]*(m//4)
    if name == "blocks":
        return [0, 0, 1, 1]*(m//4)
    assert name == "parity"
    return [i % 2 for i in range(m)]


def lift(bits):
    y = [bits[0]]
    for b in bits[1:]:
        y.append(y[-1]+(b != y[-1] % 2))
    assert [v % 2 for v in y] == bits
    sigma = [0]+[z-2*x+w for z, x, w in zip(y, y[1:], y[2:])]+[0]
    return y, sigma


def lanes(sigma):
    m = len(sigma)
    active = [j for j, v in enumerate(sigma) if v]
    assert all(sigma[i] == -sigma[j] for i, j in zip(active, active[1:]))
    d = len(active)
    gaps = [j-i for i, j in zip(active, active[1:])]
    weights = [0]*m
    for j in active:
        weights[j] += 17*sigma[j]
        weights[j-1] -= 6*sigma[j]
        weights[j+1] -= 6*sigma[j]
    shifts = [(j, c) for j, c in enumerate(weights) if c]
    w = sum(map(abs, weights))
    assert len(shifts) == 3*d-2*gaps.count(1)-2*gaps.count(2)
    assert w == 29*d-12*gaps.count(2) and w >= d
    assert max(map(abs, weights)) <= 29
    return d, shifts, w


def affine_check(bits, d):
    parity = all(v == bits[j % 2] for j, v in enumerate(bits))
    assert (d == 0) == parity
    if parity:
        for j, bit in enumerate(bits):
            assert (bits[0]+j*(bits[1]-bits[0])-bit) % 2 == 0
    else:
        assert any((x-2*y+z) % 2 for x, y, z in zip(bits, bits[1:], bits[2:]))
    for j in range(len(bits)):
        target = 4*((j//2) % 2)
        assert (2*j-1-target) % 8 in (1, 7)


def extreme(shifts, i, offset, independent, denominator, w):
    # Recompute both adverse sums with the perturbed clock settings.
    peak = [0, 0]
    for side in (-1, 1):
        moved = offset*denominator
        for j, c in shifts:
            factor = denominator+side*(-1 if independent and c < 0 else 1)
            moved += c*factor*G[abs(j-i)]
        value = magnitude(moved, w*(denominator+1))
        peak = list(map(max, peak, value))
    assert 2*peak[1] < denominator*ANGLE
    return below(peak, denominator*(ANGLE//8))


def pressure(size, err):
    return (Q(size[0], ANGLE//8-err[0]), Q(size[1], ANGLE//8-err[1]))


def measure(bits, name=None):
    m = len(bits)
    y, sigma = lift(bits)
    d, shifts, w = lanes(sigma)
    assert d == sum(x != z for x, z in zip(bits, bits[2:]))
    affine_check(bits, d)
    # L is kept in quarters and the entire observation in units of 1/(20U).
    def affine(i):
        return 2*y[i]-sum(t*(abs(i-j)-1) for j, t in enumerate(sigma))
    r = affine(0)
    slope = affine(1)-r
    gains = []
    peak_a = peak_b = peak_error = (0, 0)
    load_a = load_b = (Q(0), Q(0))
    passes_a = passes_b = True
    central = None
    for i in range(m):
        assert r+slope*i == affine(i)
        offset = 5*U*(r+slope*i-2*y[i])
        value = size = 0
        for j, c in shifts:
            t = c*G[abs(i-j)]
            value += t
            size += abs(t)
        gains.append(value)
        a = magnitude(size, w)
        b = magnitude(value, w)
        err = magnitude(value+offset, w)
        assert 10*err[1] < ANGLE
        if i == 4:
            central = err
        peak_error = tuple(map(max, peak_error, err))
        peak_a = tuple(map(max, peak_a, a))
        peak_b = tuple(map(max, peak_b, b))
        if d:
            assert 8*(100*m*d*err[1]+a[1]) < 100*m*d*ANGLE
            assert 8*(20*m*err[1]+b[1]) < 20*m*ANGLE
        if name:
            assert d > 0
            load_a = tuple(map(max, load_a, pressure(a, err)))
            load_b = tuple(map(max, load_b, pressure(b, err)))
            passes_a &= extreme(shifts, i, offset, True, 8*m*d, w)
            passes_b &= extreme(shifts, i, offset, False, 2*m, w)
    assert peak_b[1]*20 <= (5*m+2)*ANGLE
    result = d, len(shifts), w, digits(peak_error, ANGLE)
    if not name:
        if sigma == [0, 1, 0, -1, 1, -1, 0, 1, 0]:
            assert digits(central, ANGLE) == residual_control() == result[-1]
        return (*result, digits(peak_a, ANGLE))
    assert peak_a[0]*2 >= (m-3)*w*U
    assert load_a[0] >= load_b[1] > 0
    if name == "prime":
        assert sum(bits)-4 <= d <= 2*sum(bits)
        k = 18
        assert Q(4*7, 40*(k//3)) < Q(1, 2)-Q(2*7, 40)
        for i, bit in enumerate(bits):
            if bit and i+2-k > 3 and i+k < m:
                curvature = 0
                for j in range(i-k+1, i+k):
                    change = gains[j-1]-2*gains[j]+gains[j+1]
                    curvature += max(0, abs(change)-4*w)
                assert k*40*curvature > 3*ANGLE
    if name == "switch":
        assert d == 1 and (m//2-1)*ANGLE <= 40*peak_b[0]*(1+w)
    assert passes_a == below(load_a, 8*m*d)
    assert passes_b == below(load_b, 2*m)
    separate = tuple(m*d/v for v in reversed(load_a))
    together = tuple(m/v for v in reversed(load_b))
    return (*result, digits(separate), digits(together))


def short_words():
    sharp = residual_control()
    for m in range(3, 10):
        highest = greatest = -1
        for k in range(2**m):
            word = format(k, f"0{m}b")
            d, lanes_used, w, error, size = measure(list(map(int, word)))
            highest = max(highest, error)
            greatest = max(greatest, w)
            yield m, word, d, lanes_used, w, error, size
        assert greatest == 29*(m-2) and highest <= sharp
        if m == 9:
            assert highest == sharp


def stress():
    for m in (16, 32, 64, 128, 256, 512):
        for name in FAMILIES:
            bits = family(m, name)
            yield (m, name, sum(bits), *measure(bits, name))


def solve(rhs):
    # Entries of H have absolute error at most 2/U here.
    n = len(rhs)
    if not any(rhs):
        return [0]*n, 0
    h = [(G[i+1]+G[abs(i-1)]-2*G[i])//2 for i in range(n)]
    matrix = [[h[abs(i-j)] for j in range(n)] for i in range(n)]
    x = list(rhs)
    for _ in range(2000):
        residual = [U*v-sum(a*b for a, b in zip(row, x))
                    for v, row in zip(rhs, matrix)]
        largest = max(map(abs, residual))
        if largest < (U*U >> 112):
            break
        x = [v+z//U for v, z in zip(x, residual)]
    else:
        raise ArithmeticError("Unresolved trial solution")
    pad = -(-20*n*(largest+2*sum(map(abs, x)))//U)
    assert 10**20*pad < U
    return x, pad


def norms(x, pad, scale, weight_bound, peak_bound):
    size = sum(map(abs, x))
    w = magnitude(size, pad*len(x))
    peak = magnitude(max(map(abs, x)), pad)
    assert w[1] <= weight_bound*scale and peak[1] <= peak_bound*scale
    return w, (digits(w, scale), digits(peak, scale))


def gain(x, pad, start, i):
    center = span = 0
    for j, val in enumerate(x, start=start):
        g = G[abs(i-j)]
        center += g*val
        span += pad*(g+1)+abs(val)
    return center, span


def exact():
    for m in (8, 16, 32, 64):
        for name in (*FAMILIES, "parity"):
            bits = family(m, name)
            y, sigma = lift(bits)
            d, _, w = lanes(sigma)
            c, pad = solve([v*(U//4) for v in sigma[1:-1]])
            mass, lifted = norms(c, pad, U, 225*d, 225)
            assert 4*mass[0] >= d*U
            field = [gain(c, pad, 1, i) for i in range(m)]
            peak = (0, 0)
            for i, (v, err) in enumerate(field):
                peak = tuple(map(max, peak, magnitude(v, err)))
                # Add back the affine interpolation of the first two residuals.
                center = v-y[i]*(U*U//2)
                radius = err
                for j, weight in ((0, 1-i), (1, i)):
                    center -= weight*(field[j][0]-y[j]*(U*U//2))
                    radius += abs(weight)*field[j][1]
                assert abs(center) <= radius and 2*radius*10**12 < U*U

            z, bound = solve([bit*(U//2) for bit in bits])
            tail = [0, 0]+z+[0, 0]
            coefficients = [x-2*y0+z0 for x, y0, z0 in zip(tail, tail[1:], tail[2:])]
            # The second system's coefficients are on the 2U grid.
            cost, direct = norms(coefficients, 4*bound, 2*U, 900*sum(bits), 900)
            assert 4*cost[0] >= 2*d*U
            for i, bit in enumerate(bits):
                v, err = gain(coefficients, 4*bound, -1, i)
                assert abs(v-bit*U*U) <= err and err*10**12 < U*U
                assert Q(bit, 2)*Q(1, 5) < Q(1, 8)
            assert any(bits) and max(bits)*Q(1, 2)*Q(1, 4) == Q(1, 8)
            if name == "parity":
                assert mass[1] == 0 < cost[0]
            yield (m, name, d, w, *lifted, digits(peak, U*U), *direct)


def save(name, columns, rows):
    with Path(__file__).with_name(name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(columns.split())
        table.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("labels.csv", "m word D lanes W20 error9 A9", short_words())
    save("stress.csv", "m list S D lanes W20 error9 independent9 common9", stress())
    save("exact.csv", "m list D W20 lift9 lift_max9 B9 direct9 direct_max9", exact())
