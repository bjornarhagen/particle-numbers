"""462. Follow the measured angles as exact fractions of a turn."""
import csv
from fractions import Fraction as Q
from pathlib import Path


HERE = Path(__file__).resolve().parent
START = 32768
REPORTS = 3601**2


def sites(width):
    modulus, count = 5, 5
    while modulus < width:
        modulus *= 6
        count += 5
    return count


def angle(n, p, t, denominator):
    before = Q(37-13*t, 360)
    after = (Q(37+13*t, 360)+Q(n+p, denominator)) % 1
    return (after-before) % 1


def choose(residue, m, partner, reading, radix):
    # Compare all circular distances, including the cut at a full turn.
    distances = []
    for digit in range(radix):
        candidate = Q(residue+m*digit+partner, m*radix) % 1
        distance = abs(reading-candidate)
        distances.append(min(distance, 1-distance))
    closest = min(distances)
    assert distances.count(closest) == 1
    return distances.index(closest)


def control(a, n, p, t, radix, correction):
    observed = angle(n, p, t, 5*radix)
    d = choose(a, 5, correction, observed, radix)
    step = ((a+5*d-n) % (5*radix))//5
    return step-radix if 2*step > radix else step


def case(width, n, p, t):
    a = n % 5
    h = (n+p) % 5
    partner = next(j for j in (-1, 0, 1) if (a+j) % 5 == h)
    blind = control(a, n, p, t, 6, 0)
    seven = control(a, n, p, t, 7, partner)
    digits, m = [], 5
    while m < width:
        reading = angle(n, p, t, 6*m)
        d = choose(a, m, partner, reading, 6)
        digits.append(d)
        a += d*m
        m *= 6
    recovered = START+(a-START) % m
    code = sum(d*10**l for l, d in enumerate(digits))
    return 5*(1+len(digits)), code, recovered, blind, seven


def costs(j, low):
    high = 2*low
    width = high-low+1
    lower = 0
    while REPORTS**lower < width:
        lower += 1
    bits = 0
    while Q(1, 1 << bits) > Q(8, 10000*high):
        bits += 1
    bound = Q(high*78, low**2)
    scaled = -((-bound*10**18)//1)
    return j, low, sites(width), lower, bits, scaled


def write(name, columns, rows):
    with (HERE/name).open('w', newline='', encoding='ascii') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(columns.split())
        writer.writerows(rows)


def main():
    tests, controls, misses = [], [], []
    for m in range(1, 13):
        for w in (-1, 0, 1):
            width = 5*6**m+w
            for a, offset in enumerate((0, 1, width//2, width-2, width-1)):
                n = START+offset
                for p in (-1, 0, 1):
                    for t in (-1, 1):
                        values = case(width, n, p, t)
                        key = (m, w, a, p, t, n)
                        tests.append(key+values)
                        if values[2:] != (n, t if p == t else 0, t):
                            misses.append((key, values[2:]))
    f, g = 0, 1
    for j in range(157):
        if 24 <= j and j % 12 == 0:
            row = costs(j, f)
            controls.append(row)
            if row[3] >= row[2] or row[5]*200 >= 10**18:
                misses.append(row)
        f, g = g, f+g
    assert len(tests) == 1080 and len(controls) == 12
    write('tests.csv', 'm w a p t n sites code recovered blind seven', tests)
    write('controls.csv', 'j B sites lower bits scaled', controls)
    print('462 tested', len(tests), 'angle sequences and', len(controls), 'costs')
    print('462 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
