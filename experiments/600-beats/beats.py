"""One instantaneous phase at each peak. Keep the reference table fixed."""

from bisect import bisect_left
import csv
from math import atan2, cos, isqrt, sin, sqrt, tau
from pathlib import Path

HERE = Path(__file__).resolve().parent
N = 512
W = sqrt(2.5)
H = .25
DEGREE = 18
AMPLITUDES = (1, 10, 100, 300, 1000, 3000, 10000, 30000)


def controls():
    # Convergents of [1; overline(1,1,2)]. All denominators after
    # the first repetition of 1 are strictly increasing.
    scale = 10**15
    p0, p, d0, d = 1, 1, 0, 1
    index = 0
    for b in range(2, 17):
        n = 2**b
        while True:
            term = (1, 1, 2)[index % 3]
            if term*d+d0 >= n:
                break
            p0, p = p, term*p+p0
            d0, d = d, term*d+d0
            index += 1
        r = isqrt(10*d*d*scale*scale)//2
        low = max(r-p*scale, p*scale-r-1)
        bits = 0
        while low*2**bits <= scale:
            bits += 1
        assert (low+1)*2**(bits-1) <= scale
        yield n, d, p, low, low+1, bits


def coefficients(state, amp, k):
    # Scaled displacements of the two equal fields and the remaining field.
    x, z = [*state[:2]], [*state[2:]]
    r, s = [], []
    for n in range(DEGREE-1):
        u, v = -2*x[n], -2*z[n]
        for j in range(n+1):
            u -= amp*x[j]*x[n-j]
            v -= amp*z[j]*z[n-j]
        a, b = (1-k)*u-k*v, v-2*k*u
        r.append(a)
        s.append(b)
        for j in range(n+1):
            a += amp*x[j]*r[n-j]
            b += amp*z[j]*s[n-j]
        factor = 1/((n+1)*(n+2))
        x.append(a*factor)
        z.append(b*factor)
    return x, z


def evaluate(x, z, t):
    a, b, c, d = x[-1], 0., z[-1], 0.
    for j in range(DEGREE-1, -1, -1):
        a, b, c, d = t*a+x[j], t*b+a, t*c+z[j], t*d+c
    return a, b, c, d


def trajectory(amp, k):
    state = (2., 0., -1., 0.)
    yield 0., state
    time = start = 0.
    count = 1
    while count < N:
        x, z = coefficients(state, amp, k)
        end = evaluate(x, z, H)
        if 2*state[1]+state[3] > 0 >= 2*end[1]+end[3]:
            a, b = 0., H
            for _ in range(40):
                mid = (a+b)/2
                _, u, _, v = evaluate(x, z, mid)
                if 2*u+v > 0:
                    a = mid
                else:
                    b = mid
            root = time+(a+b)/2
            assert 5 < root-start < 8
            yield root, evaluate(x, z, (a+b)/2)
            count += 1
            start = root
        time += H
        state = end
        assert time-start <= 8


def reference():
    phases = sorted(((j*W) % 1, j) for j in range(N))
    sectors = {}
    for i, (p, label) in enumerate(phases):
        left = (phases[i-1][0]-int(i == 0)+p)*tau/2
        right = (p+phases[(i+1) % N][0]+int(i+1 == N))*tau/2
        sectors[label] = (cos(left), sin(left), cos(right), sin(right))
    return phases, sectors


def run(a6, dk7, phases, sectors):
    amp = a6/10**6
    k = .25+dk7/10**7
    first, wrong = None, 0
    worst = 1.
    for n, (t, (x, u, z, v)) in enumerate(trajectory(amp, k)):
        X, Y, V = (2*x+z)/3, (x-z)/3, (u-v)/3
        marker = -V/W
        theta = (atan2(marker, Y)/tau) % 1
        i = bisect_left(phases, (theta, -1))
        previous, following = phases[i-1], phases[i % N]
        label = previous[1] if (theta-previous[0]) % 1 < (following[0]-theta) % 1 else following[1]
        l, s, r, h = sectors[n]
        margin = min(marker*l-Y*s, Y*h-marker*r)
        worst = min(worst, margin)
        if label != n:
            wrong += 1
            if first is None:
                first = n
        yield (a6, dk7, n, *(round(value*1e9) for value in (t, X, Y, V)),
               label, round(margin*1e9))
    print("A,dk", a6, dk7, "first, wrong, margin, robust", first, wrong,
          worst, amp*(worst-5e-5) > 1e-7, flush=True)


def tests():
    phases, sectors = reference()
    for amp in AMPLITUDES:
        for dk in ((-10, -1, 0, 1, 10) if amp == 100 else (0,)):
            yield from run(amp, dk, phases, sectors)


def save(name, header, rows):
    with (HERE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        for n, row in enumerate(rows, 1):
            writer.writerow(row)
    print(name, n)


if __name__ == "__main__":
    save("controls.csv", "N d p low high bits", controls())
    save("tests.csv", "a6 dk7 n t X Y velocity label margin", tests())
