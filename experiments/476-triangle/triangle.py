"""476. Descending dyadic observations by direct principal angle reduction."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
R = Q(5, 2)
PAD = Q(1, 10**60)
ANGLE_PAD = Q(1, 10**88)


def pi():
    def arc(d):
        lo = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(100))
        return lo, lo+Q(1, 201*d**201)

    a, b = arc(5)
    c, d = arc(239)
    scale = 10**105
    m = (16*a-4*d)*scale//1
    assert m == (16*b-4*c)*scale//1
    return Q(m, scale)


PI = pi()


def guards():
    t, k = Q(1, 2**20), 400000
    assert 3*Q(1, 10**5)**21/factorial(21) < Q(1, 10**110)
    assert k*t >= Q(38, 100)
    assert Q(2, k*k)+2*t/10000 < Q(1, 10**8)
    x = Q(36, 100)
    assert x-x**3/6 > Q(1, 3) and Q(164, 100) < PI-x
    assert Q(1, 200*3) > Q(1, 10**8)
    e = 3*(Q(2, k*k)+t/10000)
    assert t/2+Q(1, k)+e+3*t/10000 < Q(4, 10**6)
    assert t/4+Q(1, k)+e < Q(3, 10**6)
    assert PI-Q(163, 100) > Q(77, 100)
    assert (1+t*t)/k+Q(18, k*k)+Q(12, 10000)*t+t*t < Q(1, 1000)
    assert (1-Q(18, k))/Q(4, 10)-Q(12, 10000)-3*t/4 > Q(249, 100)
    assert (1+t*t+Q(18, k))/(2-Q(12, 10000)-3*t/4) < Q(51, 100)
    error = (Q(6, k)/Q(18, 100)+Q(3, 10000)+t/8
             + Q(17, 32*k)+Q(3, 10**6)/Q(18, 100)**2)
    assert error < Q(5, 10000)
    assert R*(Q(185, 1000)+error) < Q(464, 1000)
    assert Q(2001, 1000)*Q(11, 10)/k < Q(1, 10000)


@lru_cache(maxsize=512)
def coeff(j, profile):
    t = Q(1, 2**(20+j))
    rate = (0, 2, 2, 3, 3)[profile]
    x = rate*t/R
    assert x < Q(1, 10**5) and t < Q(1, 10**5)
    sin = sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(10))
    decay = sum((-t/2)**i/factorial(i) for i in range(21))
    c = -1+17*t/32-3*(1-decay)/4
    assert -1-PAD <= c < -PAD
    return t, c, sin


def fold(y):
    # PI error <10^-105. All angles use fewer than 10^10 copies of PI.
    # Series error <10^-110. Certify the nearest-multiple decision too.
    turns = (y+PI/2)//PI
    assert 0 <= turns < 10**10
    angle = abs(y-turns*PI)
    assert angle+ANGLE_PAD < PI/2
    return angle


def read(n, profile, s, j, camera=0, flat=False):
    k = n/R
    t, c, sin = coeff(j, profile)
    if flat:
        return fold(k*t)
    assert 2/k**2 <= t/20000
    weight = Q(-1, 2) if camera and profile in (1, 2) else 1
    amplitude = (0, Q(13, 50), Q(-13, 50), Q(1, 10), Q(-1, 10))[profile]
    phase = k*t+weight*amplitude*sin-c/k
    return fold(phase+(-s if j % 2 else s)*t/20000)


def greater(x):
    assert abs(x) > PAD, 'unresolved decision'
    return x > 0


def display(value, scale=10**9):
    digit = (value-PAD)*scale//1
    assert digit == (value+PAD)*scale//1
    return digit


def trace(n, profile, s, flat=False, end=None):
    assert 10**6 <= n < 10**16
    k = n/R
    b = read(n, profile, s, -1, flat=flat)
    first = None
    j = 0
    # Under the original push, halving guarantees a hit by the first
    # kt <= .4. For the changed push use the separately specified cap.
    while end is None or j <= end:
        t = Q(1, 2**(20+j))
        assert t >= Q(1, 2**60)
        a = read(n, profile, s, j, flat=flat)
        inside = all(greater(x) for x in (a-Q(19, 100), Q(41, 100)-a,
                                         b-Q(39, 100), Q(81, 100)-b))
        score = abs(2*a-b)/t
        if j == 0:
            first = inside, score
        if inside and greater(score-2):
            if flat:
                return j
            angles = [a]+[read(n, profile, s, j, i) for i in (1, 2)]
            assert min(angles) > Q(18, 100)+PAD
            # Dividing by t costs at most 2^60, and reciprocal angles
            # cost less than a factor 32. PAD covers all final errors.
            estimate = R*sum(v/t-1/v for v in angles)/3
            plain = R*sum(angles)/(3*t)
            return (j, first, score, estimate-n,
                    display(estimate+Q(1, 2), 1), display(plain+Q(1, 2), 1))
        assert flat or k*t > Q(2, 5), 'reader did not halt by proven bound'
        j, b = j+1, a
    return -1


def write(name, header, values):
    with (HERE/name).open('w', newline='', encoding='ascii') as out:
        w = csv.writer(out, lineterminator='\n')
        w.writerow(header.split())
        w.writerows(values)


def main():
    guards()
    tests, controls, misses = [], [], []
    for r in (2, 4, 8, 12, 20):
        for sign in (-1, 1):
            target = R*(2**r*PI+Q(3*sign, 10))*2**20
            n = display(target+Q(1, 2), 1)
            for profile in range(5):
                for stress in (-1, 0, 1):
                    j, (inside, start), stop, shift, call, naive = trace(n, profile, stress)
                    key = (r, sign, n, profile, stress)
                    tests.append((*key, j, display(start), display(stop), display(shift), call, naive))
                    if not (inside and greater(Q(83, 1000)-start) and j == r+3
                            and greater(stop-Q(248, 100)) and greater(Q(262, 100)-stop)
                            and greater(Q(301, 1000)-abs(shift)) and call == n
                            and naive-n in (6, 7)):
                        misses.append(key)
    for r in (0, 1, 4, 8, 16, 24, 32):
        n = 10**6*2**r
        j, _, stop, _, call, _ = trace(n, 0, 0)
        flat = trace(n, 0, 0, True, r+5)
        controls.append((r, n, j, j+4, display(stop), call, flat))
        if not (j == r and call == n and flat == -1
                and greater(stop-Q(262, 100)) and greater(Q(263, 100)-stop)):
            misses.append(('control', r))
    assert len(tests) == 150 and len(controls) == 7
    write('tests.csv', 'r sign n p s j start stop shift call naive', tests)
    write('controls.csv', 'r n j reads stop call flat', controls)
    print('476 certified', len(tests), 'alias cases and', len(controls), 'controls')
    print('476 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
