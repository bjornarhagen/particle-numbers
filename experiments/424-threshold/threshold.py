"""424. Predict the exact sampled speed cutoff and the work near it."""
import csv
from fractions import Fraction as F
from math import ceil, factorial, floor
from pathlib import Path


BASE = Path(__file__).resolve().parent
CASES = [(4, 7), (7, 14), (8, 15), (10, 21)]
UNIT = 10**15
FINE = 10**21
NANO = 10**9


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


def sine(arg):
    lo, hi = arg
    x = (lo+hi)/2
    coefficients = (0, 1, 0, -1)
    # Horner evaluation of the degree 48 Taylor polynomial.
    num, den = coefficients[0], 1
    for degree in range(48, 0, -1):
        den *= degree*x.denominator
        num = num*x.numerator+coefficients[(degree-1) % 4]*den
    mid = F(num, den)
    error = x**49/factorial(49)+(hi-lo)/2
    return outward(mid-error, mid+error)


PI = pi_bounds()


def wave(t):
    """Enclose sin(2 pi t), folding to the first quadrant."""
    t %= 1
    if t > F(1, 2):
        lo, hi = wave(1-t)
        return -hi, -lo
    t = min(t, F(1, 2)-t)
    if not t or t == F(1, 4):
        return 4*t, 4*t
    return sine(tuple(2*p*t for p in PI))


def cosine(t):
    return wave(t+F(1, 4))


def channel(j, d):
    # j=0 denotes the continuous comparison.
    if not j:
        lo, hi = wave(d/4)
        return (2*lo/(PI[1]*d), 2*hi/(PI[0]*d)), (d/(1+d),)*2

    sl, sh = wave(d/4)
    ul, uh = wave(d/(2*j))
    vl, vh = cosine(d/(2*j))
    assert ul > 0 and vl > 0
    center = 2*sl*vl/(j*uh), 2*sh*vh/(j*ul)

    h = (1+d)/j
    q = floor(1/h)+1
    sl, sh = wave((q*h-1)/2)
    ul, uh = wave(h/2)
    assert sl >= 0 and ul > 0
    side = 1-(q-sl/uh)/j, 1-(q-sh/ul)/j
    return center, side


def root(j):
    def sign(index, unit):
        (cl, ch), (bl, bh) = channel(j, F(index, unit))
        if cl > bh:
            return 1
        if ch < bl:
            return -1
        raise ValueError(("Unresolved ordering", j, index, unit))

    lo, hi = 113*UNIT//100, 233*UNIT//200
    for unit in (UNIT, FINE):
        assert sign(lo, unit) == 1 and sign(hi, unit) == -1
        while hi-lo > 1:
            mid = (lo+hi)//2
            if sign(mid, unit) == 1:
                lo = mid
            else:
                hi = mid
        if unit == UNIT:
            stored = lo
            lo *= FINE//UNIT
            hi *= FINE//UNIT
    assert hi == lo+1
    return stored, lo


def floor_interval(lo, hi, unit):
    assert lo <= hi and floor(unit*lo) == floor(unit*hi)
    return floor(unit*lo)


def coefficient(star):
    d, f = F(star, UNIT), F(star+1, UNIT)
    wl = channel(0, f)[0][0]
    wh = channel(0, d)[0][1]
    cl, ch = cosine(f/4)[0], cosine(d/4)[1]
    low = 1/(1+f)**2+(wl-ch)/f
    high = 1/(1+d)**2+(wh-cl)/d
    assert 0 < low <= high
    return floor_interval((PI[0]*d)**2*wl/(3*high), (PI[1]*f)**2*wh/(3*low), NANO)


def level(size, star, refined):
    j = 4*size**2
    cutoff, sampled = root(j)
    assert 113*UNIT < 100*cutoff and 200*(cutoff+1) < 233*UNIT
    k = coefficient(star)
    q = floor(F(j*UNIT, UNIT+cutoff))+1
    assert q == floor(F(j*UNIT, UNIT+cutoff+1))+1
    scaled = floor_interval(F((refined-sampled-1)*j*j, FINE),
                            F((refined-sampled+1)*j*j, FINE), NANO)
    a = floor(F((star-cutoff-1)*j**3*NANO, UNIT))-j*(k+1)
    b = ceil(F((star-cutoff+1)*j**3*NANO, UNIT))-j*k
    return size, j, star, cutoff, q, k, scaled, a, b


def degree(w):
    a, b, m = F(1), w, 1
    while b < 2:
        a, b = b, 2*w*b-a
        m += 1
    assert a < 2 <= b < F(5, 2)
    return m, b


def evaluate(m, x):
    a, b = F(1), x
    for _ in range(1, m):
        a, b = b, 2*x*b-a
    return b


def additive_sum(m, x):
    a, b, total = F(0), F(1), F(0)
    for _ in range(m):
        total += b
        a, b = b, 2*x*b-a
    return total


def check_sides(j, d, center, ramp):
    pi = PI[1]
    assert F(526, 1000) < center and F(1, 2) < ramp
    t = cosine((d-1)/4)[0]
    central = 2*t/(pi*d)-(pi*d/j)**2/3
    first = d/(1+d)*wave((d-1)/4)[0]/(pi*(d-1)/2)-(pi*(d+1)/j)**2/3
    second = 2*d*t/(pi*(4-d*d))-(pi*(d+2)/j)**2/3
    assert central > F(526, 1000) and first > F(52, 100) and second > F(246, 1000)
    assert 1-central**2-F(3, 4)*(2*first**2+second**2) < F(273, 1000)

    def corner_error(l):
        return ((2*pi*(d+l))**2+4*pi*(1+d))/(8*j*j)

    z = (d-1)/(d+1)
    left = wave(z/2)[0]/(2*pi*z)-corner_error(1)
    middle = wave(d/(2+2*d))[0]*(1+d)/(pi*d)-corner_error(0)
    assert left > F(488, 1000) and middle > F(58, 100)
    assert left**2+(F(2, 5)*middle)**2 > F(291, 1000)
    assert left**4 > F(273, 1000)*F(38, 100)**2
    assert F(3, 8)/(1-(pi*(2+d)/j)**2/6) < F(38, 100)


def stopping(center, ramp, depth):
    low, high = center
    t = (low+ramp[0])/2
    upper = (high+ramp[1])/2
    assert ramp[1] < t and 1/t**2 < 9
    ratio = outward(low/upper, high/t)
    # The side contribution is bounded by (.273/.38²) times (.38/T)^p.
    side = F(38, 100)
    tail = side/t
    for i in range(depth+1):
        a, b = ratio = outward(ratio[0]**2, ratio[1]**2)
        tail = outward(tail**2, tail**2)[1]
        if a > 9:
            return i
        assert b+F(273, 1000)*tail/side**2 < 9
    raise ValueError("Unresolved seven-turn test")


def schedule(j, gap, predicted):
    lo, hi = gap
    assert 0 < lo <= hi < 1
    lower = 0
    while 123*lo*2**(lower+1) <= 1:
        lower += 1
    assert lower == 0 or 123*hi*2**lower <= 1
    s = 0
    while 2**s*lo < 24:
        s += 1
    assert 2**(s-1)*hi < 24
    t = (j-1).bit_length()
    g = 8*j*min(2+(t+1)//2, 6+16*(t-1).bit_length())
    w = F(g+24, g-24)
    m, scale = degree(w)
    assert m == predicted

    def joint(b):
        eps = F(1, 2**b)
        x = w+(w+1)*eps
        return (evaluate(m, x)-scale+eps*additive_sum(m, x))/scale

    def bits(error):
        b = 0
        while error(b) > lo:
            b += 1
        assert hi < error(b-1)
        return b

    position = bits(lambda b: F(128*(j//4+2), 2**b))
    precision = bits(lambda b: 16*joint(b))
    extra = bits(lambda b: F(8, 2**b))
    return lower, s, position, precision, extra, m


def save(name, columns, rows):
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def main():
    levels, turns = [], []
    star, refined = root(0)
    assert star//10**4 == 115383530217
    for size, predicted in CASES:
        row = level(size, star, refined)
        levels.append(row)
        j = row[1]
        f = F(row[3], UNIT)
        for case, d in enumerate((F(113, 100), F(23, 20), f-F(1, j*j), f-F(1, j**4))):
            center, ramp = channel(j, d)
            check_sides(j, d, center[0], ramp[0])
            assert ramp[1] < F(55, 100)
            gap = center[0]-ramp[1], center[1]-ramp[0]
            lower, s, position, precision, extra, m = schedule(j, gap, predicted)
            first = stopping(center, ramp, s)
            values = [floor_interval(a, b, UNIT) for a, b in (center, ramp, gap)]
            turns.append((size, case, d, *values, lower, s, first, position,
                          precision, extra, m, m+s, 2*j+(m+s)*j*j))
    assert len(levels) == 4 and len(turns) == 16
    save("levels.csv", "M J continuous15 sampled15 q K9 deficit9 lower9 upper9", levels)
    save("turns.csv", "M case d C15 B15 gap15 lower steps first position_bits joint_bits "
         "extra_bits degree total products", turns)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
