"""Select directions from lengths and decode by interval updates or short lifts."""

import csv
from fractions import Fraction as F
from math import floor, isqrt, lcm
from pathlib import Path


BASE = Path(__file__).resolve().parent
SCALE = 10**12
LOW = F(157, 50)
HIGH = F(22, 7)


def examples(m, b):
    J = 4*m*m
    eps = F(1, J**5)
    chi = (F(1, 2), F(1, J), F(1, 2), F(1, 2), F(0), F(0), F(0))[b]
    nu = (F(1, 720), F(1, 512*J), F(1, 1024*m), F(1, 65536*m),
          F(1, 2048), F(1, 128), F(0))[b]
    delta = (1-chi)/2
    factor, absolute = [(2, 0), (2, 0), (0, F(J, 2)), (0, F(31*J, 20)),
                        (F(4, 3), 0), (0, 0), (0, 2*J)][b]
    K_low = LOW*factor+absolute
    K_high = HIGH*factor+absolute
    A_low = max(0, 1-2*(factor+absolute/LOW)/J)
    B = max(F(0), 1-(F(1, 2)+F(2, J))*(factor+absolute/HIGH))
    if b <= 3:
        assert B == 0 and nu > 0 and (128*nu)**2*(1+K_high) <= (chi*A_low)**2
    else:
        assert not absolute or B == 0
        assert 128*nu <= B*(B+F(1, J))
    if nu:
        assert 3*m*eps+6*HIGH*nu/32 < nu

    if b in (0, 5):
        lengths = [F(1)]*J
        C2 = (1+eps)**2
    else:
        if b in (1, 4):
            center, R = F(1, 13), F(1, 2)
        elif b == 2:
            center, R = 1-F(1, J), F(4, J)
        else:
            center, R = F(0), F(9, 8*J)

        def integral(*coeffs):
            return 2*sum(F(c, 2*i+1) for i, c in enumerate(coeffs))

        area = R*integral(1, -2, 1)
        norm = R*integral(1, -4, 6, -4, 1)
        cost = integral(0, 16, -32, 16)/R
        assert area == 16*R/15 and norm == 256*R/315 and cost == 256/(105*R)
        C2 = norm+2*eps*area+eps*eps
        assert cost*R*R <= 3*C2 and K_low*K_low*R*R >= 3
        lengths = []
        for j in range(J):
            diff = abs(F(j, J)-center)
            x = min(diff, 1-diff)
            H = max(0, 1-(x/R)**2)**2
            lengths.append(H if nu else H+eps)
    assert C2*9*m*m >= 1

    # Use integer lengths divided by one common square root.
    unit = lcm(*(x.denominator for x in lengths))
    weights = [int(unit*x) for x in lengths]
    assert all(F(w, unit) == x for w, x in zip(weights, lengths))
    offset = []
    for j in range(J):
        u = F(j % (J//2), J)
        bend = (1 if j < J//2 else -1)*u*(1-2*u)
        offset.append(F(1, 7)+delta*bend+(-1)**j*nu/(32*m))
    return weights, unit**2*C2, offset, delta, nu, B


def geometry(J):
    """Check both extreme separations, including the last partial block."""
    for q in range(1, J//4+1):
        c = 1 if q < 16 else 1 << (q.bit_length()-5)
        assert 64*c <= J and (q < 16 or 16*c <= q < 32*c)
        count = (J+c-1)//c
        for start in range(J):
            j = (start+q) % J
            a, b = start//c, j//c
            assert 1 <= (b-a) % count <= 33
            low = (b*c-(min(J, (a+1)*c)-1)) % J
            high = (min(J, (b+1)*c)-1-a*c) % J
            assert 7*q <= 8*low <= 8*high <= 9*q
            assert 2*high < J


def sparse_pairs(weights):
    J = len(weights)
    level = list(range(J))
    c = 1
    while c*64 <= J:
        assert len(level) == (J+c-1)//c
        for k, i in enumerate(level):
            for offset in range(1, 34):
                yield i, level[(k+offset) % len(level)]
        level = [max(level[i:i+2], key=weights.__getitem__) for i in range(0, len(level), 2)]
        c *= 2


def winners(weights, pairs):
    """Return the best score and tie-break fields for every distance cap."""
    J = len(weights)
    best = [(-1, 0, 0, 0)]*(J//2+1)
    visits = 0
    for i, j in pairs:
        visits += 1
        q = (j-i) % J
        if 2*q > J or (2*q == J and i > j):
            i, j, q = j, i, J-q
        assert 0 < q <= J//2
        key = q*min(weights[i], weights[j]), -q, -i, -j
        if key > best[q]:
            best[q] = key
    for q in range(1, len(best)):
        best[q] = max(best[q], best[q-1])
    return best, visits


def choose(m, b, weights, C2, delta, nu):
    J = len(weights)
    small, visits = winners(weights, sparse_pairs(weights))
    all_pairs = ((i, j) for i in range(J) for j in range(i+1, J))
    full, count = winners(weights, all_pairs)
    assert visits < 67*J and 2*count == J*(J-1)
    W = m*m-1
    while W:
        Q = J//(2*W)
        score, nq, ni, nj = small[Q]
        top, na, nx, ny = full[Q]
        assert 0 < score <= top
        h = (W+1)//2
        assert ((1-2*delta)*h*score)**2 > (J*nu)**2*C2
        yield (m, J, b, W, Q, -ni, -nj, -nq, -nx, -ny, -na, SCALE*score//top, visits)
        W //= 2


def lift(change, target):
    answer = change+floor(target-change+F(1, 2))
    assert 2*abs(answer-target) < 1
    return answer


def rounded(x, square):
    """Floor of x plus the nonnegative square root of square."""
    a, b = x.numerator, x.denominator
    root = isqrt(floor(square*b*b))
    assert root**2 <= square*b*b < (root+1)**2
    return (a+root)//b


def narrow(rows, y, weights, C2, delta, nu):
    J = len(weights)
    low, high = 1, J//4
    for row in rows:
        W, _, i, j, q = row[3:8]
        t = F(q, J)
        noise2 = (nu/(2*min(weights[i], weights[j])))**2*C2
        bound = (1-2*delta)*((W+1)//2)*t
        assert 4*noise2 < bound**2 and high-low <= W
        z = lift(y[j]-y[i], (low+high)*t/2)
        outer = max(low*t-z, z-high*t)-delta*t
        assert outer <= 0 or outer**2 <= noise2
        space = 1-(high-low+2*delta)*t
        assert space > 0 and space**2 > 4*noise2
        low = max(low, -rounded(delta-z/t, noise2/t**2))
        high = min(high, rounded(delta+z/t, noise2/t**2))
        assert 0 <= high-low <= W//2
        yield low, high, z


def pair_counts(m, rows, weights, C2, offset, delta, nu):
    N, J = m*m, len(weights)
    sites = {j for row in rows for j in row[5:7]}
    assert len(sites) <= 2*len(rows) == 2*(N-1).bit_length()
    assert all(weights[j] > 0 for j in sites)
    total = first = worst = witness = 0
    for n in range(1, N+1):
        seen = {j: (F(n*j, J)+offset[j]) % 1 for j in sites}
        widths = []
        for row, (low, high, z) in zip(rows, narrow(rows, seen, weights, C2, delta, nu)):
            assert low <= n <= high
            i, j, q = row[5:8]
            assert z == F(n*q, J)+offset[j]-offset[i]
            widths.append(high-low+1)
        assert len(widths) == len(rows) and widths[-1] == 1
        total += sum(widths)
        first += widths[0]
        depth = widths.index(1)+1
        if depth > worst:
            worst, witness = depth, n
    return len(sites), -1, 0, first, total, worst, witness


def longest(weights, threshold2):
    J = len(weights)
    good = [w*w >= threshold2 for w in weights]
    if all(good):
        return 0, J
    start = length = 0
    for j, keep in enumerate(good):
        if keep and not good[j-1]:
            k = 1
            while good[(j+k) % J]:
                k += 1
            if k > length:
                start, length = j, k
    return start, length-1


def short_lifts(y, J, begin, doubling, cuts):
    result = F(0)
    previous = 1
    for step in doubling:
        prediction = result*step/previous
        result = lift(y[(begin+step) % J]-y[begin], prediction)
        previous = step
        yield 0, step, result
    speed = 4*result
    for i, j in zip(cuts, cuts[1:]):
        change = y[(begin+j) % J]-y[(begin+i) % J]
        yield i, j, lift(change, speed*(j-i)/J)


def arc_counts(m, weights, C2, offset, delta, nu, B):
    N, J = m*m, len(weights)
    T = B/4
    g = nu/(2*T) if nu else 0
    begin, steps = longest(weights, T*T*C2)
    d = 1-F(steps, J)
    assert 1-2*d >= B/3+F(1, J)
    assert g < F(1, 60)
    for h in range(steps+1):
        w = weights[(begin+h) % J]
        assert w > 0 and w*w >= T*T*C2
        if nu:
            assert (4*w*nu/(32*m))**2 <= nu*nu*C2
    doubling = [1]
    while doubling[-1] < N:
        doubling.append(min(2*doubling[-1], N))
    cuts = list(range(0, steps, N))+[steps]
    sites = {(begin+j) % J for j in doubling+cuts}
    assert len(sites) <= (N-1).bit_length()+5 and all(weights[j] for j in sites)
    for n in range(1, N+1):
        seen = {j: (F(n*j, J)+offset[j]) % 1 for j in sites}
        total = F(0)
        for k, (i, j, z) in enumerate(short_lifts(seen, J, begin, doubling, cuts)):
            t = F(j-i, J)
            assert z == n*t+offset[(begin+j) % J]-offset[(begin+i) % J]
            assert abs(z-n*t) <= delta*t+g < F(1, 7)
            if k >= len(doubling):
                total += z
        assert abs(total-n*(1-d)) <= d/2+g < (1-d)/2
        assert floor(total/(1-d)+F(1, 2)) == n
    return len(sites), begin, steps, 0, 0, 0, 0


def generate():
    pairs, bands, predictions = [], [], {}
    inputs = 0
    for m in (10, 11, 16, 20):
        N, J = m*m, 4*m*m
        geometry(J)
        for b in range(7):
            w, C2, phi, delta, nu, B = examples(m, b)
            if b < 4:
                rows = list(choose(m, b, w, C2, delta, nu))
                pairs.extend(rows)
                info = pair_counts(m, rows, w, C2, phi, delta, nu)
            else:
                info = arc_counts(m, w, C2, phi, delta, nu, B)
            inputs += N
            bands.append((m, J, b, w.count(0), *info))
            reads, _, steps, first, _, worst, n = info
            if b == 0:
                predictions["last", m] = rows[-1][7] == {10: 132, 11: 132, 16: 512, 20: 528}[m]
                if m == 20:
                    predictions["first", m] = first == 2*N-1
                    predictions["depth", m] = worst == 2
                    predictions["count", m] = n == 1
                else:
                    predictions["depth", m] = worst == 1
            elif b == 1:
                predictions["loss", m] = min(row[11] for row in rows) < SCALE
                for row in rows:
                    i, j, q, x, y, d = row[5:11]
                    predictions["ratio", m, row[3]] = 4*q*min(w[i], w[j]) > 3*d*min(w[x], w[y])
            elif b < 4:
                for k, row in enumerate(rows):
                    predictions["distance", m, b, k] = row[7] == (4 if k and b == 2 else 2)
                    predictions["best", m, b, k] = row[11] == SCALE
                predictions["sites", m, b] = reads == (4 if b == 2 else 2)
                predictions["depth", m, b] = worst == 1
            elif b == 4:
                predictions["run", m] = 87*J < 100*steps < 89*J
            else:
                predictions["run", m, b] = steps == J
                predictions["sites", m, b] = reads == (N-1).bit_length()+4
    assert len(pairs) == 124 and len(bands) == 28 and inputs == 6139
    return pairs, bands, [name for name, ok in predictions.items() if not ok]


def save(name, columns, rows):
    with (BASE/name).open("w", newline="", encoding="ascii") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)
    print("445", name, len(rows))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    pairs, bands, misses = generate()
    save("pairs.csv", "M J b W Q i j q all_i all_j all_q ratio12 visits", pairs)
    save("bands.csv", "M J b erased directions start steps first total worst n", bands)
    print("Forecast misses", misses)
