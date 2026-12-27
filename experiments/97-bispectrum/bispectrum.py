"""Read the same binary rings with local triples and a two-tone mixer."""
import csv
from decimal import Decimal, localcontext
from functools import lru_cache
from math import lcm, pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BITS = (8, 12, 16, 24, 32)
PRIMES = (3, 5, 7, 11, 13, 17, 19)
ODD_POLYGONS = {9: 3, 15: 3}
SCALE = 10**55
COUNTS = "classes distinct singletons largest"


def rings(n):
    """One integer per orbit, the minimum over every starting slot."""
    limit = (1 << n) - 1
    m = np.arange(1, limit, dtype=np.uint32)
    for shift in range(1, n):
        m = m[m <= ((m >> shift) | (m << (n-shift)) & limit)]
    turns = [((m >> j) | (m << (n-j))) & limit for j in range(n)]
    pop = np.fromiter((i.bit_count() for i in range(limit + 1)), dtype=np.uint8)
    return turns, pop


def codes(rows):
    """Label identical integer rows without approximate comparisons."""
    x = np.ascontiguousarray(rows)
    records = x.view(np.dtype((np.void, x.dtype.itemsize*x.shape[1]))).ravel()
    return np.unique(records, return_inverse=True)[1].ravel()


def report(writer, n, groups, labels, *settings):
    for name, use in groups.items():
        counts = np.bincount(labels[use])
        writer.writerow((n, name, *settings, counts.sum(), np.count_nonzero(counts),
                         (counts == 1).sum(), counts.max()))


def spatial(writer, groups, turns, pop):
    n = len(turns)
    pairs = [turns[0] & t for t in turns]
    report(writer, n, groups, codes(np.column_stack([pop[v] for v in pairs])), "pairs")
    columns = []
    for width in range(2*n//3 + 1):
        columns.extend(pop[v & turns[width]] for v in pairs[:width+1])
        report(writer, n, groups, codes(np.column_stack(columns)), width)


@lru_cache(None)
def cyclotomic(m):
    """Divide z^m−1 by the lower cyclotomic polynomials. Coefficients start at z⁰."""
    poly = np.zeros(m+1, np.int64)
    poly[0], poly[-1] = -1, 1
    for j in range(1, m):
        if m % j:
            continue
        div = cyclotomic(j)
        quotient = np.zeros(len(poly)-len(div)+1, np.int64)
        for k in reversed(range(len(quotient))):
            quotient[k] = poly[k+len(div)-1]
            poly[k:k+len(div)] -= quotient[k]*div
        assert not poly.any()
        poly = quotient
    return poly


def powers(m):
    """Rows are z^k reduced modulo Φ_m. The first φ(m) rows form a basis."""
    c = cyclotomic(m)[:-1]
    out = np.zeros((m+1, len(c)), np.int64)
    out[0, 0] = 1
    for i in range(m):
        out[i+1, 1:] = out[i, :-1]
        out[i+1] -= out[i, -1]*c
    assert np.array_equal(out[m], out[0])
    return out[:m]


def cosine(j, m):
    """Real part of exp(−2πij/m) in units of 10^−55."""
    with localcontext() as ctx:
        ctx.prec = 80
        tau = Decimal("6.283185307179586476925286766559005768394338798750211641949889184615632812572418")
        x = tau*min(j, m-j)/m
        term = total = Decimal(1)
        for i in range(2, 100, 2):
            term *= -x*x/(i*(i-1))
            total += term
        assert abs(term) < Decimal("1e-75")
        return int((SCALE*total).to_integral_value())


def polynomials(x):
    """Integer coefficients of n³ B. Count all a+b−2c with multiplicities."""
    n = x.shape[1]
    j = np.arange(n)
    pairs = sum(x[:, [a]] * x[:, (j-a) % n] for a in j)
    return sum(x[:, [c]] * pairs[:, (j+2*c) % n] for c in j)


def projections(x):
    """Return exact equality labels and high-precision numerators for S, Re B, Im B."""
    n = x.shape[1]
    m = lcm(8, n)
    basis = powers(m)
    real = np.array([cosine(j, m) for j in range(basis.shape[1])], dtype=object)
    d = polynomials(x)
    assert np.array_equal(d.sum(axis=1), x.sum(axis=1)**3)
    den = 2*n**3*SCALE
    labels, values = [], []
    for eighths in (1, 0, 2):
        k = (np.arange(n)*(m//n) + eighths*(m//8)) % m
        # Twice the real projection equals the sum of two conjugate terms.
        coeff = d @ (basis[k] + basis[-k])
        labels.append(codes(coeff))
        # Short blocks limit storage for arbitrary-precision integers.
        nums = np.concatenate([coeff[i:i+512] @ real for i in range(0, len(x), 512)])
        # A rational value has no higher basis coefficients. Its numerator
        # is then exact, even if it lands precisely on a bin boundary.
        irr = np.any(coeff[:, 1:] != 0, axis=1)
        assert np.all(abs(nums)*8 <= den)
        rem = ((8*nums[irr] + den)*(1 << max(BITS))) % (2*den)
        error = int(np.max(abs(coeff).sum(axis=1)))  # allow one unit per cosine
        assert np.all(np.minimum(rem, 2*den-rem) > (8*error << max(BITS)))
        values.append(nums)
    return labels, values, den


def mixer(a, b, samples):
    t = (2*pi/samples)*np.arange(samples)
    v = 2*np.real(a[..., None]*np.exp(1j*t) + b[..., None]*np.exp(1j*(2*t+pi/4)))
    return (v**3).mean(axis=-1)/6


def pulse(mask):
    """Rebuild experiment 89's group 274, including its fractional grid origin."""
    z = (np.arange(256)+.375)/256
    t = np.minimum(4*z, (1-z)/.75)
    p = 35*t**4 - 84*t**5 + 70*t**6 - 20*t**7
    mu = 4*p.mean()/13
    gain = 1/sqrt(4*(p*p).mean()/13-mu*mu)
    u = gain*(mask[:, None]*p[None, :]-mu)
    pos = np.arange(13)[:, None]+z
    response = [np.mean(p*np.exp(-2j*pi*k*z/13)) for k in (1, 2)]
    vel = [np.mean(u*np.exp(-2j*pi*k*pos/13)) for k in (1, 2)]
    calibrated = np.array(vel)/(gain*np.array(response))
    return calibrated, gain, *map(abs, response)


def examples(n):
    if n not in PRIMES:
        if n == 4:
            a, b = [0, 1], [0, 2]
        elif n % 2 == 0:
            a = list(range(n//2))
            b = [0, *a[2:], n//2+1]
        else:
            step = ODD_POLYGONS[n]
            a, b = ([0, *range(i, n, step)] for i in (1, 2))
        yield "composite", a, b
    if n >= 6:
        q, s = divmod(n, 3)
        a = [0, q-1, 2*q-1+(s == 2)]
        yield "mirror", a, sorted((-i) % n for i in a)
    if n == 13:
        yield "launch89", [0, 1, 3, 9], [0, 2, 5, 6]


def save_example(writer, n, kind, group, pair, gap):
    for which, points in zip("AB", pair, strict=True):
        mask = np.isin(np.arange(n), points).astype(float)
        a, b = np.fft.fft(mask, norm="forward")[1:3]
        product = a*a*b.conjugate()
        extra = [""]*4
        if kind == "launch89":
            (u, v), gain, r1, r2 = pulse(mask)
            extra = [gain, r1, r2, max(abs(a-u), abs(b-v))]
            a, b = u, v
        s = (product.real + product.imag)/sqrt(2)
        writer.writerow((n, kind, group, which, " ".join(map(str, points)), product.real,
                         product.imag, s, mixer(a, b, 7), mixer(a, b, 6), gap, *extra))


def spectral(writer, sample, groups, turns):
    n = len(turns)
    x = (np.column_stack(turns) & 1).astype(np.int64)
    labels, values, den = projections(x)
    exact, real, imag = labels
    s, u, v = values
    a, b = np.fft.fft(x, axis=1, norm="forward")[:, 1:3].T
    product = a*a*b.conjugate()
    for nums, observed in zip(values, (mixer(a, b, 7), product.real, product.imag), strict=True):
        assert np.max(np.abs((nums/den).astype(float)-observed)) < 1e-12
    for channel, ids in (("shifted", exact), ("plain", real),
                         ("complex", codes(np.column_stack([real, imag])))):
        report(writer, n, groups, ids, channel, "exact")

    def bins(nums, depth):
        return np.minimum((1 << depth)-1,
                          ((8*nums+den)*(1 << depth)//(2*den)).astype(np.int64))

    for bits in BITS:
        z = np.column_stack([bins(u, bits//2), bins(v, bits//2)])
        for channel, data in (("shifted", bins(s, bits)[:, None]),
                              ("plain", bins(u, bits)[:, None]), ("complex", z)):
            report(writer, n, groups, codes(data), channel, bits)
    if n in PRIMES:
        for group, use in groups.items():
            if use.sum() < 2:
                continue
            order = np.flatnonzero(use)[np.argsort(s[use], kind="stable")]
            diffs = np.diff(s[order])
            j = diffs.argmin()
            pair = [np.flatnonzero(x[k]) for k in order[j:j+2]]
            save_example(sample, n, "closest", group, pair, diffs[j]/den)
    for kind, a, b in examples(n):
        save_example(sample, n, kind, "all", (a, b), "")


def output(file, header):
    w = csv.writer(file, lineterminator="\n")
    w.writerow(header.split())
    return w


def main():
    with (HERE/"windows.csv").open("w", newline="") as a, \
         (HERE/"resolution.csv").open("w", newline="") as b, \
         (HERE/"examples.csv").open("w", newline="") as c:
        windows = output(a, "n group width "+COUNTS)
        resolution = output(b, "n group channel bits "+COUNTS)
        sample = output(c, "n kind group which mask re im s seven six gap gain p1 p2 calibration")
        for n in range(3, 20):
            turns, pop = rings(n)
            groups = {"all": np.ones(len(turns[0]), bool), "half": pop[turns[0]] == n//2}
            spatial(windows, groups, turns, pop)
            spectral(resolution, sample, groups, turns)
            print(f"97  {n} slots, {len(turns[0])} nonconstant rotation classes", flush=True)


if __name__ == "__main__":
    main()
