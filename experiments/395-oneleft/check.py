"""Audit saved bounds. Add --details to certify the launch and every residual."""
import argparse
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
M, P = 192, 18
GRID = 1 << 96
S = 5*GRID
PERIOD = lcm(*range(1, 19))
CAPS = (F(13, 8), F(7, 4), F(2))
FACTORS = (F(9, 8), F(6, 5), F(4, 3))


def read(name, header, length):
    with (HERE/name).open(encoding="ascii", newline="") as handle:
        rows = csv.reader(handle)
        assert next(rows) == header.split()
        data = [tuple(map(int, row)) for row in rows]
    assert len(data) == length and all(len(row) == len(header.split()) for row in data)
    return data


def check_constants():
    mu = F(7, 4)
    assert 1/(48*mu**2)+1/mu < 1
    assert (1+1/(4*mu))**2/2+F(1, 2)+25/(4*mu**2) < 4
    assert F(14142, 10000)**2 < 2
    r = F(19, 20)
    assert 2*(r-r**3/3)**2 > F(939, 1000)**2
    assert F(3, 4)/(1-F(3, 4)**2)+(r-F(3, 4))/(1-r*r) < 4
    for radius, factor in zip(CAPS, FACTORS):
        center = mu*mu+F(17, 16)
        bound = max(center, abs(center-3*(radius+F(1, 256))**2))
        exponent = bound/(16*mu)-F(1, 32)
        assert 0 < exponent < 1
        assert (factor-1-exponent)*2*(1-exponent) > exponent**2


def bounds(steps, misses):
    errors = [F(0), F(0)]
    valid = [True, True]
    at_cut = {}
    for n, row in enumerate(steps, 1):
        step, b, v, e0, e1, e2, j, cap, y, z = row
        assert n == step and min(row) >= 0
        candidates = [i for i, radius in enumerate(CAPS, 1)
                      if radius*S >= v and b <= (radius*S-v)**2]
        assert cap == min(candidates, default=0)
        tail = e1+64*e2
        costs = (F(e0+tail), F(j, PERIOD)+F(tail, P))
        for k, stored in enumerate((y, z)):
            factor = FACTORS[0 if k == 0 else cap-1]
            result = factor*(errors[k]+costs[k]/(64*S**3))
            assert stored-1 < GRID*result <= stored
            errors[k] = F(stored, GRID)
            ok = cap == 1 if k == 0 else cap > 0
            if valid[k] and (not ok or errors[k] >= F(1, 256)):
                misses.append((("coarse", "refined")[k], n))
                valid[k] = False
        if n in (48, 160):
            at_cut[n] = min((e for e, flag in zip(errors, valid) if flag), default=None)
    return at_cut


def endpoint_tests(rows, cut, misses):
    expected = [(n, m) for n in (48, 160) for m in range(-M, M+1)]
    assert [row[:2] for row in rows] == expected
    fields = {(n, m): a for n, m, a, _ in rows}
    if 64*sum(fields[48, m] for m in range(-M, M+1)) >= -S:
        misses.append("first center")
    if 64*sum((1-2*(m % 2))*fields[48, m] for m in range(-M, M+1)) <= S:
        misses.append("second center")
    if cut[48] is None:
        misses.append("early signs unresolved")
    modes = {m: (a, u) for n, m, a, u in rows if n == 160}
    real = [0]*(M+2)
    power = [0]*(4*M+1)
    quadratic = 0
    for m, (a, velocity) in modes.items():
        real[abs(m-1)] -= a
        quadratic += velocity**2*64+(m*a)**2
        for k, (other, _) in modes.items():
            power[2*M+m-k] += a*other
    if real[0]-sum(map(abs, real[1:])) <= F(S, 32):
        misses.append("final projection")
    power[2*M] -= S**2
    density = F(quadratic, 128*S**2) + F(sum(x*x for x in power), 4*S**4)
    energy = density*16*F(22, 7)
    y = cut[160]
    if y is None:
        misses.append("final count and energy unresolved")
    else:
        if y >= F(1, 1000):
            misses.append("error target")
        for target in (F(939, 1000), F(8, 10)):
            left = target-4*y**2-energy
            if left <= 0 or left**2 <= energy*(4*y)**2:
                misses.append(("energy", target))


def times_cos(values):
    result = {}
    for m, a in values.items():
        for k in (m-1, m+1):
            result[k] = result.get(k, F(0))+a/2
    return result


def initial():
    """Repeated cosine shifts of the field after removing its first harmonic."""
    field, speed = [F(0)]*(2*M+1), [F(0)]*(2*M+1)
    field[M] = field[M+2] = F(1, 10)
    power, factor = {0: F(1)}, F(1)
    for j in range(24):
        for m, x in power.items():
            field[M+m+2] += factor*x/2
            field[M+m] -= factor*x/2
        power = times_cos(times_cos(power))
        factor *= F(2*j+1, 2*j+2)
    for m, x in power.items():
        field[M+m+1] -= x/8
        speed[M+m+1] -= x/128
    assert sum(field) == F(3, 40)
    assert sum(field[::2])-sum(field[1::2]) == F(13, 40)
    assert sum(speed)*8 == -F(1, 16)
    assert (sum(speed[::2])-sum(speed[1::2]))*8 == F(1, 16)
    return [x*S for x in field], [x*S for x in speed]


BITS = 336


def evaluate(row):
    value = 0
    for x in reversed(row):
        value = (value << BITS)+x
    return value


@lru_cache(maxsize=4)
def shift(length):
    units = ((1 << (length*BITS))-1)//((1 << BITS)-1)
    return units << (BITS-2)


def recover(product, length):
    # Shift each coefficient by one quarter of the radix before taking bytes.
    data = (product+shift(length)).to_bytes(length*42, "big")
    return [int.from_bytes(data[k-42:k], "big")-(1 << 334)
            for k in range(len(data), 0, -42)]


def check_short():
    assert (2*S)**3*(2*M+1)**2*(P+1)**2 < 1 << 324
    for row in ([2*S, -1, 3, -2*S], [-2*S, 1, 0, 2*S]):
        expected = [0]*(3*len(row)-2)
        for i, a in enumerate(row):
            for j, b in enumerate(row):
                for k, c in enumerate(reversed(row)):
                    expected[i+j+k] += a*b*c
        packed = evaluate(row)**2 * evaluate(row[::-1])
        assert recover(packed, len(expected)) == expected


def check_series(record, w, cubic, density):
    """Rebuild the cubic by squaring the unreflected field first."""
    assert len(cubic) == P-1
    assert len(w) == P+1
    for row in w:
        assert len(row) == 2*M+1
        assert all(type(x) is int and abs(x) <= 2*S for x in row)
    direct = [evaluate(row) for row in w[:-2]]
    reverse = [evaluate(row[::-1]) for row in w[:-2]]
    power = recover(direct[0]*reverse[0], 4*M+1)
    assert density == power and record[1] == sum(map(abs, power))
    squares = []
    for a in range(P-1):
        value = 2*sum(direct[i]*direct[a-i] for i in range((a+1)//2))
        if a % 2 == 0:
            value += direct[a//2]**2
        squares.append(value)
    body = 0
    average = 0
    for a in range(P-1):
        packed = sum(squares[a-i]*reverse[i] for i in range(a+1))
        coefficients = recover(packed, 6*M+1)
        assert coefficients == cubic[a]
        squared = 0
        divisor = 4096*(a+2)*(a+1)*S**2
        for index, coefficient in enumerate(coefficients):
            m = index-3*M
            defect = 64*coefficient
            if -M <= m <= M:
                k = m+M
                defect += divisor*w[a+2][k]
                defect += S**2*(256*(a+1)*w[a+1][k] + (m**2-64)*w[a][k])
                assert -divisor < 2*defect <= divisor
            body += abs(defect)
            squared += defect**2
        upper = 1+isqrt(squared-1) if squared else 0
        assert upper**2 >= squared and (upper == 0 or (upper-1)**2 < squared)
        average += upper*(PERIOD//(a+1))
    assert record[3] == body and record[6] == average
    high = 0
    for m in range(-M, M+1):
        position = m+M
        symbol = m*m-64
        high += abs(symbol*w[P][position])
        high += abs(symbol*w[P-1][position] + 256*P*w[P][position])
    assert record[4] == S**2*high
    mass = [sum(abs(x) for x in layer) for layer in w]
    assert record[2] == sum(mass)-mass[0]
    assert record[5] == sum(x*y*z for i, x in enumerate(mass)
                            for j, y in enumerate(mass) for k, z in enumerate(mass)
                            if i+j+k >= P-1)


def full_audit(steps, endpoints):
    import series

    check_short()
    field, speed = initial()
    saved = {n: [(a, u) for cut, _, a, u in endpoints if cut == n] for n in (48, 160)}
    candidates = iter(series.steps())
    for row in steps:
        w, cubic, density = next(candidates)
        assert w[0] == field and w[1] == speed
        check_series(row, w, cubic, density)
        # Horner evaluation at one of the field and its derivative.
        field, speed = [], []
        for col in zip(*w):
            value, derivative = col[-1], 0
            for coefficient in reversed(col[:-1]):
                derivative += value
                value += coefficient
            field.append(value)
            speed.append(derivative)
        n = row[0]
        if n in saved:
            assert saved[n] == [(a, 8*v) for a, v in zip(field, speed)]
        if n % 20 == 0:
            print("395 independently checked", n, "of 160 polynomials", flush=True)
    assert next(candidates, None) is None


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    check_constants()
    steps = read("steps.csv", "n b v e0 e1 e2 j cap coarse96 refined96", 160)
    endpoints = read("endpoint.csv", "n m field velocity", 770)
    misses = []
    cuts = bounds(steps, misses)
    endpoint_tests(endpoints, cuts, misses)
    if details:
        full_audit(steps, endpoints)
        print("395 checked the exact launch, joins, residuals, bounds and endpoints.")
    else:
        print("395 checked saved step bounds and endpoints. Full audit requires --details.")
    print("misses", misses)


if __name__ == "__main__":
    main()
