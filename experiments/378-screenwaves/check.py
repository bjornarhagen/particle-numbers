"""Independent exact and NumPy checks for 378, with no compiled solver."""
import argparse
import csv
from fractions import Fraction as F
from math import ceil, exp, floor, isfinite, pi
from pathlib import Path

import numpy as np


BASE = Path(__file__).resolve().parent
CONTROL = "".join("00010010 01010010 10010010 01000100 00100010 "
                  "00010000 10000000 00000000 10000001".split())


# Each pair bounds an exact value. Round products and reciprocals outward.
def point(x):
    return F(x), F(x)


def add(*terms):
    return tuple(map(sum, zip(*terms)))


def mul(a, b):
    products = [x*y for x in a for y in b]
    return F(floor(min(products)*S), S), F(ceil(max(products)*S), S)


def scale(a, n, d=1):
    return mul(a, point(F(n, d)))


def reciprocal(a):
    low, high = a
    assert high >= low > 0
    return F(floor(S/high), S), F(ceil(S/low), S)


def root(function):
    a, b = 0, 2*S
    while b-a > 1:
        mid = (a+b)//2
        if function(F(mid, S)) <= 0:
            a = mid
        else:
            b = mid
    left, right = F(a, S), F(b, S)
    assert function(left) <= 0 < function(right)
    return left, right


def sqrt_box(interval):
    return tuple(root(lambda x: x*x-y)[i] for i, y in enumerate(interval))


def arc(q):
    k, partial = 0, F(0)
    while True:
        term = F((-1)**k, (2*k+1)*q**(2*k+1))
        if abs(term)*S < 1:
            return min(partial, partial+term), max(partial, partial+term)
        partial += term
        k += 1


def product(z, w):
    a, b = z
    c, d = w
    return add(mul(a, c), scale(mul(b, d), -1)), add(mul(a, d), mul(b, c))


def coefficient(angle):
    # (2+exp(iθ))/|2+exp(iθ)|², with norm²=5+4cos θ
    x, y = angle
    factor = reciprocal(add(point(5), scale(x, 4)))
    return mul(add(point(2), x), factor), mul(y, factor)


def density_words():
    t = root(lambda x: 16*x**3-3*(3-x*x)**2)
    assert F(9, 10) < t[0] < t[1] < 1
    sq = mul(t, t)
    denom = reciprocal(add(point(1), sq))
    angle = mul(add(point(1), scale(sq, -1)), denom), mul(scale(t, 2), denom)
    a, b = coefficient(angle)
    first = scale(b, 2), scale(a, -2)
    second = coefficient(product(angle, angle))
    cosine = scale(sqrt_box(point(3)), 1, 2)
    step = (sqrt_box(scale(add(point(1), cosine), 1, 2)),
            sqrt_box(scale(add(point(1), scale(cosine, -1)), 1, 2)))
    double = cosine, point(F(1, 2))
    pi_box = scale(add(arc(2), arc(3)), 4)
    factor = scale(reciprocal(pi_box), 3)
    assert 12*(pi_box[0]/2-F(2, 19))/pi_box[1]-F(1, 6) > 5
    assert 2+3*floor(6-F(1, 6)) == 17

    def jump(z, w):
        return product(z, (add(w[0], point(-1)), w[1]))

    one = two = point(1), point(0)
    totals = [point(0)]
    for _ in range(24):
        u = product(first, jump(one, step))[1]
        v = product(second, jump(two, double))[1]
        cell = add(point(F(1, 2)), mul(factor, add(u, scale(v, 1, 2))))
        assert 0 < cell[0] < cell[1] < 1
        totals.append(add(totals[-1], cell))
        one = product(one, step)
        two = product(two, double)
    assert totals[-1][0] <= 12 <= totals[-1][1]
    words = []
    for l in range(4):
        values = [0]
        for interval in totals[1:-1]:
            low, high = add(interval, point(F(l, 4)))
            k = floor(high)
            if not k < low <= high < k+1:
                raise ArithmeticError("undecided cell")
            values.append(k)
        values.append(12)
        bits = [values[j+1]-values[j] for j in range(24)]
        assert sum(bits) == 12 and set(bits) == {0, 1}
        words.append("".join(map(str, bits)))
    return words


def make_mask(word, offset, direction):
    starts = {direction*j % 3: direction*j for j in (0, 1, offset)}
    assert len(starts) == 3
    text = "".join(word[((k-starts[k % 3]) % 72)//3] for k in range(72))
    assert text.count("1") == 36
    return text


def histograms(text):
    # Row i collects bits at offset i from each of the 72 origins.
    word = np.array(list(text), dtype=np.int64)
    labels = np.arange(72)
    grid = word[(labels[:, None]+labels) % 72]
    pairs = 2*word+grid
    pair_counts = np.bincount((4*labels[:, None]+pairs).ravel(), minlength=72*4)
    triples = 2*pairs[:, None, :]+grid[None, :, :]
    which = 8*np.arange(72*72).reshape(72, 72, 1)
    counts = np.bincount((which+triples).ravel(), minlength=72*72*8)
    return pair_counts, counts.reshape(72, 72, 8)


def exact_rows():
    global S
    for precision in (160, 320, 640):
        S = 1 << precision
        try:
            words = density_words()
            break
        except ArithmeticError:
            print("Uncertain at", precision, "bits")
    else:
        raise SystemExit("Unresolved floor.")
    avg = F(10, 4)-F(15, 5)+F(6, 6)
    square = F(100, 7)-F(300, 8)+F(345, 9)-F(180, 10)+F(36, 11)
    assert avg == F(1, 2) and square == F(181, 462)
    assert F(3, 4)+(1-16*avg+64*square)/4 == 16*F(181, 462)-1
    rows = []
    for pair in range(1, 13):
        l, k = divmod(pair-1, 3)
        word, d = words[l], (17, 14, 20)[k]
        left, right = [make_mask(word, d, s) for s in (1, -1)]
        symmetry = [int(any(right == v[r:]+v[:r] for r in range(72)))
                    for v in (left, left[::-1])]
        x, a = histograms(left)
        y, b = histograms(right)
        assert np.array_equal(x, y)
        assert np.all(a.sum(axis=-1) == 72) and np.all(b.sum(axis=-1) == 72)
        delta = (a-b)[:, :, 7]
        assert np.array_equal(a-b, delta[:, :, None]*[-1, 1, 1, -1, 1, -1, -1, 1])
        wins = np.maximum(a, b).sum(axis=2)
        i, j = divmod(int(wins.argmax()), 72)
        score = F(int(wins[i, j]), 144)
        points = F(72+int(wins[i, j]), 288)
        gap = abs(int(delta[i, j]))
        assert score == F(18+gap, 36) and points == F(36+gap, 72)
        rows.append([pair, l, d, word, left, right, *symmetry, i, j,
                     int(delta[i, j]), score, points])
    return rows


def primitive(inputs, q):
    def pulse(size):
        # Mean of the exact pulse in each half-grid interval of a slot.
        y = np.arange(size+1, dtype=float)/size
        z = 1-np.abs(2*y-1)
        fourth = (z*z)*(z*z)
        integral = 1.25*fourth-1.5*(fourth*z)+.5*(fourth*z*z)
        return size*np.diff(np.where(y <= .5, integral, .5-integral))

    cells = []
    for bits, strength, slots in inputs:
        mask = np.array(list(bits), dtype=float)[:, None]
        if slots:
            shape = np.tile(pulse(2*q//slots), slots)
            velocity = 27*mask*shape-3
        else:
            shape = np.pad(pulse(q), q//2)
            velocity = strength*(8*mask*shape-1)
        cells.append(velocity.ravel())
    prefix = np.cumsum(cells, axis=1)
    assert prefix.shape == (len(inputs), 144*q) and np.all(prefix[:, -1] == 0)
    return np.roll(prefix, 1, axis=1)*(pi/(18*q))


def shifted(p, q):
    dt = pi/(18*q)
    rho = exp(-dt/4)
    even = np.ones_like(p[:, ::2], dtype=complex)
    odd = 1+.5j*rho*(np.roll(p[:, ::2], -1, axis=1)-p[:, ::2])
    layers = []

    def advance(before, current, direction):
        mid = .5*(current+np.roll(current, direction, axis=1))
        return mid+rho**2*(mid-before)+dt**2*rho*(1-np.abs(mid)**2)*mid

    for half in range(1, 63*q+2):
        even = advance(even, odd, 1)
        if half >= 63*q-1:
            layers.append(even)
        if half <= 63*q:
            odd = advance(odd, even, -1)
    return layers


def centered(p, q):
    dt = pi/(18*q)
    g = dt/4
    previous = current = np.zeros_like(p[:, ::2], dtype=complex)
    layers = []
    for tick in range(126*q+3):
        half_grid = p[:, tick % 2::2]
        plus = np.roll(half_grid, -(tick//2), axis=1)
        minus = np.roll(half_grid, (tick+1)//2, axis=1)
        z = .5j*exp(-tick*g)*(plus-minus)
        u = 1+z+current
        if tick >= 126*q-2 and not tick % 2:
            layers.append(u)
        if tick == 126*q+2:
            break
        force = (1-np.abs(u)**2)*u+z/16
        left = np.roll(current, 1, axis=1)
        right = np.roll(current, -1, axis=1)
        new = (1.5*current+.25*(left+right)-(1-g)*previous+dt**2*force)/(1+g)
        previous, current = current, new
    return layers


def inspect(layers, reference):
    past, u, future = layers
    h = 8*pi/u.shape[1]
    next_u = np.roll(u, -1, axis=1)
    products = next_u*np.conj(u)
    angles = np.sum(np.angle(products), axis=1)/(2*pi)
    counts = np.rint(angles)
    assert np.all(np.abs(angles-counts) < 1e-6)
    chord = next_u-u
    inside = ((np.conj(u)*chord).real < 0) & ((np.conj(next_u)*chord).real > 0)
    distance = np.minimum(np.abs(u), np.abs(next_u))
    distance[inside] = np.abs(products.imag[inside])/np.abs(chord[inside])
    radius = distance.min(axis=1)
    speed = np.abs(future-past)/(2*h)
    energy = h*np.sum(.5*(speed**2+(np.abs(chord)/h)**2)+.25*(1-np.abs(u)**2)**2, axis=1)
    if reference is None:
        difference = np.zeros_like(radius)
    else:
        step = reference.shape[1]//u.shape[1]
        difference = np.abs(u-reference[:, ::step]).max(axis=1)
    assert np.all(np.isfinite([radius, energy, difference]))
    assert np.all(radius > 1e-6) and np.all(energy >= 0) and np.all(difference >= 0)
    return [(int(w), float(r), float(e), float(d))
            for w, r, e, d in zip(counts, radius, energy, difference, strict=True)]


def calculate(masks, cases, fine):
    results = {}
    for start in range(0, len(cases), 6):
        batch = cases[start:start+6]
        keys = [(case, label) for case in batch for label in range(2)]
        inputs = []
        for case, label in keys:
            if case:
                mask, index = divmod(case-1, 4)
                inputs.append((masks[mask][4+label], 6-index, 0))
            else:
                inputs.append((CONTROL, 0, label+1))
        reference = None
        for q in ((64, 32) if fine else (16, 8)):
            p = primitive(inputs, q)
            d = shifted(p, q)
            if q == 64:
                reference = d[1]
            for method in ("DZ" if fine else "D"):
                stats = inspect(d if method == "D" else centered(p, q), reference)
                for (case, label), val in zip(keys, stats, strict=True):
                    results[case, method, q, label] = val
    return results


def grouping(masks, measurements):
    groups = [[] for _ in range(7)]
    for case in range(1, 49):
        flags = masks[(case-1)//4][6:8]
        x, y, u, v = [measurements[case, "D", q, k]
                      for q in (8, 16) for k in (0, 1)]
        tier = 5
        if u[0] != v[0]:
            tier = 4
        if abs(u[0])+abs(v[0]) == 1:
            tier = 3
            if min(u[1], v[1]) > .8 and max(u[2], v[2]) < .9:
                tier = 2
                if (x[0], y[0]) == (u[0], v[0]) and min(x[1], y[1]) > .8 and max(x[2], y[2]) < .9:
                    tier = 1
        groups[6 if any(flags) else tier].append(case)
    ranked = [(case, tier) for tier, group in enumerate(groups) for case in group]
    return {case: (tier, rank) for rank, (case, tier) in enumerate(ranked, 1)}


def decisions(masks, coarse, fine, ranking, selected):
    checks, accepted = {}, {0: 0}
    for i, row in enumerate(masks, 1):
        checks["symmetry", i] = not any(row[6:8])
        checks["three movies", i] = row[-2] > F(11, 20)
    checks["original counts", 1] = [coarse[1, "D", 16, k][0] for k in (0, 1)] == [0, -1]
    checks["four in tier 1",] = sum(t == 1 for t, _ in ranking.values()) >= 4
    for case in selected:
        runs = [fine[case, method, q, k]
                for method in "DZ" for q in (32, 64) for k in (0, 1)]
        clear = [r > .8 and e < .9 for _, r, e, _ in runs]
        if case == 0:
            for j, run in enumerate(runs):
                assert run[0] == -(j % 2)
                checks["control clarity", j] = clear[j]
            continue
        counts = [{v[0] for v in runs[k::2]} for k in (0, 1)]
        if ranking[case][0] == 1:
            checks["tier 1 counts", case] = all(
                counts[k] == {coarse[case, "D", 8, k][0]} for k in (0, 1))
        agree = all(len(c) == 1 for c in counts)
        target = {abs(run[0]) for run in runs} == {0, 1}
        close = True
        for k in (0, 1):
            d = fine[case, "Z", 64, k][-1]
            checks["decreasing discrepancy", case, k] = d < fine[case, "Z", 32, k][-1]
            close &= d < .05
        accepted[case] = int(ranking[case][0] <= 5 and agree and target and all(clear) and close)
    checks["candidate",] = any(accepted.values())
    return accepted, checks


def table(file, header, count):
    with (BASE/file).open(encoding="ascii", newline="") as handle:
        reader = csv.reader(handle, strict=True)
        assert next(reader) == header.split(), file
        rows = list(reader)
    assert len(rows) == count and all(len(row) == len(header.split()) for row in rows)
    return rows


def verify_measurements(rows, fields, cases, fine):
    keys = [(case, method, q, k) for case in cases for method in ("DZ" if fine else "D")
            for q in ((32, 64) if fine else (8, 16)) for k in range(2)]
    saved = {}
    for key, row in zip(keys, rows, strict=True):
        case, method, q, k = key
        if fine:
            prefix = [cases.index(case), case, method, q, k]
        else:
            prefix = [case, 1+(case-1)//4, 6-(case-1) % 4, q, k]
        w, r, e, d = fields[key]
        assert row[:6] == list(map(str, [*prefix, w])), key
        values = [float(row[6]), float(row[7]), float(row[8]) if fine else 0.]
        assert values[0] > 1e-6 and min(values[1:]) >= 0
        for value, expected in zip(values, (r, e, d), strict=True):
            assert isfinite(value) and abs(value-expected) <= 1e-6, (key, value, expected)
        saved[key] = (w, *values)
    return saved


def main(details):
    if not __debug__:
        raise SystemExit("Enable assertions.")
    masks = exact_rows()
    saved = table("masks.csv", "pair l d bits C D shift flip i j delta movies points", 12)
    for row, data in zip(saved, masks, strict=True):
        assert row == list(map(str, data)), data[0]

    cases = list(range(1, 49))
    coarse = calculate(masks, cases, False)
    screen = table("screen.csv", "case pair a q label winding radius energy tier rank", 192)
    coarse_file = verify_measurements(screen, coarse, cases, False)
    ranking = grouping(masks, coarse)
    assert ranking == grouping(masks, coarse_file)
    for row in screen:
        assert row[-2:] == list(map(str, ranking[int(row[0])]))

    selected = [0, *list(ranking)[:4]]
    fine = calculate(masks, selected, True)
    refine = table("refine.csv", "rank case method q label winding radius energy difference candidate", 40)
    fine_file = verify_measurements(refine, fine, selected, True)
    accepted, checks = decisions(masks, coarse, fine, ranking, selected)
    assert (accepted, checks) == decisions(masks, coarse_file, fine_file, ranking, selected)
    for row in refine:
        assert row[-1] == str(accepted[int(row[1])])
    if details:
        for case in selected:
            print("case", case, "D64", [fine[case, "D", 64, k] for k in (0, 1)])
    print("378 checked 12 masks, 192 coarse and 40 refined measurements")
    print("Candidates in order", [i for i in selected if accepted[i]])
    print(len(checks)-sum(checks.values()), "missed forecasts")
    for key, ok in checks.items():
        if not ok:
            print("miss", *key)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
