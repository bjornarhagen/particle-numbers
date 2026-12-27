"""462. Verify every lift with integer sectors, and costs by matrix powers."""
import argparse
import csv
from pathlib import Path


def sector(n, p, t, a, m, r, correction):
    # Coordinates are degrees times r*m. Center the nearest sector at
    # zero before taking the quotient. Test strict interior separately.
    units = r*m
    observed = 360*(n+p)+(2*13*t)*units
    gap = observed-360*(a+correction)
    step = 360*m
    index = (2*gap+step)//(2*step)
    assert 2*abs(gap-index*step) < step
    return index % r


def first(n, p, t, radix):
    answer = sector(n, p, t, n % 5, 5, radix, p if radix == 7 else 0)
    true = (n//5) % radix
    delta = answer-true
    return min((delta, delta+radix, delta-radix), key=abs)


def sequence(n, p, t, depth):
    # Construct the ideal digits by integer division, independently
    # of what the perturbed comparison selects.
    h = (n+p) % 5
    partner = (h-(n % 5)+2) % 5-2
    assert partner in (-1, 0, 1)
    ideal = n//5
    digits = []
    wrong = []
    for level in range(depth):
        ideal, expected = divmod(ideal, 6)
        m = 5*6**level
        a = n % 5+5*sum(d*6**i for i, d in enumerate(digits))
        got = sector(n, p, t, a, m, 6, partner)
        digits.append(got)
        if got != expected:
            wrong.append(level+1)
    code, value = 0, 0
    for digit in reversed(digits):
        code = code*10+digit
        value = value*6+digit
    base = 5*value + n % 5
    period = 5*6**depth
    recovered = base-((base-32768)//period)*period
    return wrong, [5+depth*5, code, recovered, first(n, p, t, 6), first(n, p, t, 7)]


def fib(j):
    def multiply(x, y):
        return [[sum(x[i][k]*y[k][l] for k in (0, 1)) for l in (0, 1)]
                for i in (0, 1)]

    power = [[1, 1], [1, 0]]
    result = [[1, 0], [0, 1]]
    while j:
        if j % 2:
            result = multiply(power, result)
        power = multiply(power, power)
        j //= 2
    return result[1][0]


def bounds(j):
    low = fib(j)
    # Smallest power strictly above B is the first that covers W=B+1.
    reports = (2*(1600*9//8)+1)**2
    powers = range(low.bit_length()+1)
    depth = next(s for s in powers if 5*6**s > low)
    lower = next(s for s in powers if reports**s > low)
    assert 5*6**(depth-1) <= low and reports**(lower-1) <= low
    bits = (2500*low-1).bit_length()
    assert 2**(bits-1) < 2500*low <= 2**bits
    scaled = (156*10**18+low-1)//low
    assert (scaled-1)*low < 156*10**18 <= scaled*low
    return [j, low, 5*(1+depth), lower, bits, scaled]


def compare(name, columns, expected):
    with Path(__file__).resolve().with_name(name).open(encoding='ascii', newline='') as f:
        rows = csv.reader(f)
        assert next(rows) == columns.split()
        for i, want in enumerate(expected, 2):
            got = next(rows)
            assert got == [str(x) for x in want], (name, i, got, want)
        assert next(rows, None) is None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--details', action='store_true')
    args = parser.parse_args()
    tests, misses = [], []
    for m in range(1, 13):
        for w in range(-1, 2):
            width = 5*6**m+w
            depth = m+int(w > 0)
            assert 5*6**(depth-1) < width <= 5*6**depth
            end = 32767+width
            counts = (32768, 32769, (end+32769)//2, end-1, end)
            for a, n in enumerate(counts):
                for p in range(-1, 2):
                    for t in range(-1, 2, 2):
                        wrong, values = sequence(n, p, t, depth)
                        row = [m, w, a, p, t, n]+values
                        tests.append(row)
                        if (wrong or row[8] != n or row[9] != t*int(t == p)
                                or row[10] != t):
                            misses.append((row, wrong))
    controls = [bounds(12*i) for i in range(2, 14)]
    for row in controls:
        if row[2] <= row[3] or row[-1] >= 5*10**15:
            misses.append(row)
    compare('tests.csv', 'm w a p t n sites code recovered blind seven', tests)
    compare('controls.csv', 'j B sites lower bits scaled', controls)
    if args.details:
        print('462 recoveries', sum(x[5] == x[8] for x in tests))
        print('462 incorrect first digits, blind and seven',
              [sum(x[i] != 0 for x in tests) for i in (9, 10)])
        print('462 sites and bits at largest pair', controls[-1][2], controls[-1][4])
    print('462 checked', len(tests), 'angle sequences and', len(controls), 'costs')
    print('462 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
