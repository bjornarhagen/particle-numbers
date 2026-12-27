"""Certify three separated slips for a two-harmonic launch. Run python run.py 203."""
import csv
from fractions import Fraction
from functools import lru_cache
from math import isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
K, P, H = 128, 16, 16
S, UNIT = 2**80, 2**128
MULT = lcm(*range(1, 3*P+2))
DEN = 16*S**3*H*MULT
SPACING = 512
WINDOWS = ((244, 250, -1), (259, 264, -1), (267, 272, 1))  # Time in units of 1/64.


def save(name, headers, data):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(headers.split())
        out.writerows(data)


def up(x):
    return 1+isqrt(x-1) if x else 0


def launch():
    c = [(0, 0)]*(2*K+1)
    v = c.copy()
    c[K] = S, 0
    for sign in (-1, 1):
        v[K+sign] = sign*S//H, S//(8*H)
        v[K+2*sign] = sign*5*S//(8*H), 0
    return c, v


def join(rows):
    field = []
    speed = []
    for col in zip(*rows):
        x, y = zip(*col)
        field.append((sum(x), sum(y)))
        speed.append((sum(i*a for i, a in enumerate(x)), sum(i*b for i, b in enumerate(y))))
    return field, speed


CAP = 16*S
LIMIT = 4*((P+1)*(2*K+1))**2*CAP**3
WIDTH = (LIMIT.bit_length()+8)//8
HALF = 1 << (WIDTH*8-1)
assert LIMIT < HALF
OFFSET = {n: int.from_bytes(HALF.to_bytes(WIDTH, "little")*n, "little")
          for n in (4*K+1, 6*K+1)}


def pack(row):
    return sum(x << (8*WIDTH*i) for i, x in enumerate(row))


def convolution(left, right, j):
    real, imag = 0, 0
    for i in range(max(0, j-len(right)+1), min(j+1, len(left))):
        x, y = left[i]
        a, b = right[j-i]
        p, q = x*a, y*b
        real += p-q
        imag += (x+y)*(a+b)-p-q
    return real, imag


def unpack(value, n):
    data = (value+OFFSET[n]).to_bytes(n*WIDTH, "little")
    return [int.from_bytes(data[i:i+WIDTH], "little")-HALF for i in range(0, n*WIDTH, WIDTH)]


def build(first, velocity):
    data, pos, neg, density = [], [], [], []

    def add(row):
        assert len(row) == 2*K+1
        assert all(max(abs(x), abs(y)) <= CAP for x, y in row)
        a, b = zip(*row)
        pos.append((pack(a), pack(b)))
        neg.append((pack(a[::-1]), -pack(b[::-1])))
        data.append(row)

    add(first)
    add(velocity)
    upper = integral = 0
    for j in range(3*P+1):
        if j <= 2*P:
            pair = convolution(pos, neg, j)
            density.append(pair)
            x, y = [unpack(value, 4*K+1) for value in pair]
            if not j:
                constant = x[2*K]
                assert y[2*K] == 0
            upper += sum(up(a*a+b*b) for a, b in zip(x, y, strict=True))
        cube = convolution(pos, density, j)
        rx, ry = [[16*v for v in unpack(z, 6*K+1)] for z in cube]
        if j <= P:
            divisor = 16*H**2*S**2*(j+1)*(j+2)
            next_row = []
            for m, (a, b) in enumerate(data[j], -K):
                k = m+3*K
                x, y = data[j+1][m+K] if j < P else (0, 0)
                rx[k] += S**2*((m*m-16)*a + 8*H*(j+1)*x)
                ry[k] += S**2*((m*m-16)*b + 8*H*(j+1)*y)
                if j+2 <= P:
                    c, d = (divisor//2-rx[k])//divisor, (divisor//2-ry[k])//divisor
                    rx[k] += divisor*c
                    ry[k] += divisor*d
                    next_row.append((c, d))
            if next_row:
                add(next_row)
        integral += up(sum(x*x+y*y for x, y in zip(rx, ry, strict=True)))*(MULT//(j+1))
    return data, upper, max(0, 2*constant-upper), integral


def propagate(y, upper, lower, cost):
    limit = 1536*H*S**2
    grow = max(0, 165*S**2-64*lower, 192*upper-257*S**2)
    assert 0 <= lower <= upper <= 36*S**2 and grow < limit
    return -(-((y*DEN+UNIT*cost)*(limit+grow)**4)//(DEN*(limit-grow)**4))


def terminal(pos, vel):
    gradient = sum(k*k*(a*a+b*b) for k, (a, b) in enumerate(pos, -K))
    speed = 16*H**2*sum(a*a+b*b for a, b in vel)
    potential = 0
    for lag in range(2*K+1):
        x = y = 0
        for (a, b), (c, d) in zip(pos[lag:], pos):
            x += a*c+b*d
            y += b*c-a*d
        potential += (S*S-x)**2 if lag == 0 else 2*(x*x+y*y)
    j = (gradient+speed)*S*S+8*potential
    root = (up(j)+4*S-1)//(4*S)
    margin = 0
    for k, (a, b) in enumerate(pos, -K):
        margin += isqrt(a*a+b*b) if k == -1 else -up(a*a+b*b)
    energy = 88000*(root+6*(S//4096))**2 < 939*7*S**2
    return j, root, margin, int(4096*margin > 5*S), int(energy)


def norms(data):
    tt = tx = xx = t = x = 0
    for j, row in enumerate(data):
        for l, (a, b) in enumerate(row, -K):
            v = up(a*a+b*b)
            t += j*v
            x += abs(l)*v
            tt += j*(j-1)*v
            tx += j*abs(l)*v
            xx += l*l*v
    return t, x, tt, tx, xx


@lru_cache(maxsize=512)
def trig(a, b, chart):
    # y=a/b. The charts advance counterclockwise when y increases on 0 and 2.
    c, s, r = b*b-a*a, 2*a*b, a*a+b*b
    if chart in (1, 2):
        c = -c
    if chart >= 2:
        s = -s
    factor = r**K
    x, y = 1, 0
    cos, sin = [], []
    for _ in range(K+1):
        cos.append(x*factor)
        sin.append(y*factor)
        x, y = x*c-y*s, y*c+x*s
        factor //= r
    return cos, sin, r**K


def evaluate(values, unit, dx=False):
    cosine, sine, _ = unit
    re = im = 0
    for m, (x, y) in enumerate(values, -K):
        r = cosine[abs(m)]
        s = sine[abs(m)]*(1 if m >= 0 else -1)
        if dx:
            x, y = -m*y, m*x
        re += r*x-s*y
        im += s*x+r*y
    return re, im


def intervals(step):
    start = 4*(step-1)
    split = any(start < b < start+4 for event in WINDOWS for b in event[:2])
    depth = 2 if split else 0
    for k in range(1 << depth):
        left = start+k*(4 >> depth)
        right = left+(4 >> depth)
        sign = next((s for lo, hi, s in WINDOWS if lo <= left < right <= hi), 0)
        yield k, depth, sign


def orient(v, w, den, a, b, sign):
    # Both derivative vectors have the same denominator. Column errors use DEN.
    x, y = v
    h, k = w
    area = sign*(x*k-y*h)
    linear = a*(abs(h)+abs(k))+b*(abs(x)+abs(y))
    return area*DEN*DEN > linear*DEN*den+a*b*den*den


def cover(step, data, measures, e, d, chart, start, depth, sign):
    mt, mx, tt, tx, xx = measures

    @lru_cache(maxsize=128)
    def time(i, p):
        x, y = 2*i+1, 2 << p
        weights = [x**j*y**(P-j) for j in range(P+1)]
        speed = [0]+[H*j*weights[j-1] for j in range(1, P+1)]
        sums, rates = [], []
        for col in zip(*data):
            parts = tuple(zip(*col))
            sums.append(tuple(sum(v*w for v, w in zip(part, weights)) for part in parts))
            if sign:
                rates.append(tuple(sum(v*w for v, w in zip(part, speed)) for part in parts))
        return sums, rates, S*y**P

    visited = missing = ruled = signed = max_p = max_q = 0
    stack = [(start, depth, 0, 0)]
    while stack:
        i, p, j, q = stack.pop()
        visited += 1
        max_p, max_q = max(max_p, p), max(max_q, q)
        pos, vel, base = time(i, p)
        angle = trig(2*j+1, 2 << q, chart)
        size = base*angle[-1]
        point = evaluate(pos, angle)
        # Dyadic costs multiplied by DEN on each coordinate.
        slow, wide = DEN//(S << (p+1)), DEN//(S << q)
        position = e+slow*mt+wide*mx
        if max(map(abs, point))*DEN > size*position:
            ruled += 1
            continue
        if sign:
            vt = tuple(4*v for v in evaluate(vel, angle))
            vx = evaluate(pos, angle, dx=True)
            a = d+16*(tt*slow+tx*wide)
            b = d+(tx*slow+xx*wide)//4
            if orient(vt, vx, 4*size, a, b, sign):
                signed += 1
                continue
        if p == depth+20 and q == 20:
            missing += 1
        elif p < depth+20 and (slow*mt >= wide*mx or q == 20):
            stack.extend((2*i+b, p+1, j, q) for b in range(2))
        else:
            stack.extend((i, p, 2*j+b, q+1) for b in range(2))
    time.cache_clear()
    return step, start, depth, chart, sign, visited, ruled, signed, missing, max_p, max_q


def ray(points):
    value = 0
    for i, (x, y, _) in enumerate(points):
        r, s, _ = points[i-1]
        cross = r*y-s*x
        if s <= 0 < y and cross > 0:
            value += 1
        elif y <= 0 < s and cross < 0:
            value -= 1
    return value


def distance(a, b):
    # Squared distance to the nearest point of one segment, in physical field units.
    x, y, d = a
    u, v, q = b
    r, s = u*d-x*q, v*d-y*q
    if r*x+s*y >= 0:
        return x*x+y*y, d*d
    if r*u+s*v <= 0:
        return u*u+v*v, q*q
    return (x*v-y*u)**2, r*r+s*s


def polygon(step, pos, xx, e):
    vertices = []
    for chart in range(4):
        for i in range(SPACING):
            a = i if not chart % 2 else SPACING-i
            unit = trig(a, SPACING, chart)
            x, y = evaluate(pos, unit)
            vertices.append((x, y, S*unit[-1]))
    tolerance = e+xx*(DEN//(2*SPACING**2*S))
    failures = 0
    low = None
    for i, v in enumerate(vertices):
        a, b = distance(vertices[i-1], v)
        failures += a*DEN**2 <= b*tolerance**2
        lower = isqrt((a << 160)//b)
        low = lower if low is None else min(low, lower)
    conjugate = [(x, -y, d) for x, y, d in vertices]
    return (step, len(vertices), tolerance, low, failures,
            ray(vertices), ray(conjugate), ray(conjugate[::-1]))


def run():
    # Uniform 156 allowances. Per-step U, propagation rate and Y are checked below.
    radius = Fraction(5, 4096)
    assert Fraction(4, 9)+Fraction(352, 21) < 25
    assert (12+radius)*radius < Fraction(1, 64) and 6+radius < 7
    assert 1+Fraction(1, 36)+Fraction(2, 9)*(12+radius)**2 < 36
    assert 6*K+1 < 28**2 and 148+Fraction(1, 16) < 149
    assert DEN % (S << 25) == DEN % (UNIT << 2) == 0
    field, speed = launch()
    steps, terminals, boxes, winding = [], [], [], []
    y = total = 0
    for i in range(1, 20*H+1):
        data, upper, lower, cost = build(field, speed)
        y = propagate(y, upper, lower, cost)
        total += cost
        e = 5*y*(DEN//UNIT)
        derivative = 596*e+e//4+28*total
        serial = " ".join(str(z) for row in data for pair in row for z in pair)
        steps.append((i, upper, lower, cost, y, e, derivative, serial))
        if 4096*y >= UNIT:
            print("203 Y bound failed at step", i, flush=True)
            break
        bound = norms(data)
        for start, depth, sign in intervals(i):
            for quadrant in range(4):
                boxes.append(cover(i, data, bound, e, derivative, quadrant, start, depth, sign))
        field, speed = join(data)
        done = False
        if i % H == 0:
            print("203 certified estimates through", i//H, flush=True)
            if i >= 13*H:
                end = terminal(field, speed)
                terminals.append((i, *end))
                done = bool(end[-1])
        if i in (64, 66, 72) or done or i == 20*H:
            winding.append(polygon(i, field, bound[-1], e))
        if done:
            break
    save("steps", "step upper lower integral Y128 position derivative coefficients", steps)
    save("terminal", "step J root80 margin80 dominance energy", terminals)
    save("boxes", "step start depth chart orientation visited excluded oriented unresolved "
         "time_depth angle_depth", boxes)
    save("polygons", "step vertices tolerance minimum80 unresolved winding conjugate reflected", winding)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
