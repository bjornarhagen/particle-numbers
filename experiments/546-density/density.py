"""Build local rotations, pack the modes and decode quantized launches."""

import csv
from cmath import exp
from math import floor, fsum, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TESTS = ("q kind p K rank integer complex modes vector field full direct fft "
         "mode_error site_error velocity_error").split()
CONTROLS = "q s brightness_gap complex_gap alias_gap velocity_gap lower_bits".split()


def distance(x, y):
    return sqrt(fsum(abs(a-b)**2 for a, b in zip(x, y, strict=True)))


def amplitudes(q, kind):
    size = 1 << q
    d = 1 << (q//2)
    rank = d if kind >= 2 else 1
    c = [0j]*size
    for a in range(rank):
        c[a*d+a] = 1/sqrt(rank)
    if kind % 2:
        # Walsh on both registers for the product, on the first for the pair.
        first = 0 if kind == 1 else q//2
        for bit in range(first, q):
            m = 1 << bit
            for base in range(0, size, 2*m):
                for j in range(base, base+m):
                    c[j], c[j+m] = c[j]+c[j+m], c[j]-c[j+m]
        norm = sqrt(1 << (q-first))
        c = [x/norm for x in c]
    return [x*(1, 1j, -1, -1j)[j % 4] for j, x in enumerate(c)], rank


def transform(samples, roots, inverse=False):
    """Unitary transform, positive sign for the launch."""
    size = len(samples)
    z = list(samples)
    r = 0
    for j in range(1, size):
        bit = size//2
        while r & bit:
            r -= bit
            bit //= 2
        r += bit
        if j < r:
            z[j], z[r] = z[r], z[j]
    products = 0
    m = 1
    while m < size:
        step = size//(2*m)
        for off in range(m):
            factor = roots[off*step]
            if inverse:
                factor = factor.conjugate()
            for j in range(off, size, 2*m):
                u, w = z[j], z[j+m]*factor
                z[j], z[j+m] = u+w, u-w
                products += 1
        m *= 2
    d = sqrt(size)
    return [x/d for x in z], products


def pack_modes(c, q, p):
    """Pack low bits first. Zero-pad only the last byte."""
    buf = bytearray()
    word = used = 0

    def put(value, bits):
        nonlocal word, used
        word |= (value & ((1 << bits)-1)) << used
        used += bits
        while used >= 8:
            buf.append(word & 255)
            used -= 8
            word >>= 8

    k = sum(x != 0 for x in c)
    put(k, q+1)
    scale = 1 << (p-2)
    for j, x in enumerate(c):
        if x:
            put(j, q)
            for part in (x.real, x.imag):
                a = floor(part*scale+.5)
                assert -2*scale <= a < 2*scale
                put(a, p)
    length = 8*len(buf)+used
    if used:
        buf.append(word)
    return buf, length, k


def unpack_modes(buf, q, p):
    stream = iter(buf)
    word = used = 0

    def take(bits):
        nonlocal word, used
        while used < bits:
            word |= next(stream) << used
            used += 8
        out = word & ((1 << bits)-1)
        word >>= bits
        used -= bits
        return out

    def component():
        a = take(p)
        if a >= 1 << (p-1):
            a -= 1 << p
        return a/(1 << (p-2))

    c = [0j]*(1 << q)
    last = -1
    for _ in range(take(q+1)):
        j = take(q)
        assert j > last
        c[j] = complex(component(), component())
        last = j
    assert not word and next(stream, None) is None
    return c


def quantize(samples, p):
    scale = 1 << (p-2)

    def nearest(x):
        y = floor(x*scale+.5)
        assert -2*scale <= y < 2*scale
        return y/scale

    return [complex(nearest(x.real), nearest(x.imag)) for x in samples]


def gaps(size, roots):
    d = sqrt(size)

    def launch(n):
        return [roots[j*n % size]/d for j in range(size)]

    a, b = launch(1), launch(2)
    return (distance([abs(x)**2 for x in a], [abs(x)**2 for x in b]),
            distance(a, b), distance(a, launch(size+1)),
            distance([-1.25*x for x in a], [1.25*x for x in a]))


def cells(values):
    return tuple(floor(x*10**6+.5) for x in values)


def run():
    tests, controls = [], []
    round_trip = 0.
    for q in (4, 8, 12, 16):
        size, d = 1 << q, 1 << (q//2)
        roots = [exp(1j*tau*j/size) for j in range(size)]
        for kind in range(4):
            c, rank = amplitudes(q, kind)
            u, fft = transform(c, roots)
            v = [-1.25*x for x in u]
            original, backward = transform(u, roots, True)
            round_trip = max(round_trip, distance(c, original))
            assert fft == backward == q*size//2
            for p in (4, 8, 12, 16):
                buf, length, k = pack_modes(c, q, p)
                decoded = unpack_modes(buf, q, p)
                assert decoded == quantize(c, p)
                measured, _ = transform(quantize(u, p), roots, True)
                errors = (distance(c, decoded), distance(c, measured),
                          distance(v, quantize(v, p)))
                dense = 2*p*size
                tests.append((q, kind, p, k, rank, q, 2*p, length, dense,
                              dense, 2*dense, k*size, fft, *cells(errors)))
                if q == 16 and p == 4:
                    print("kind", kind, "errors", errors)
        witness = gaps(size, roots)
        for s in (4, 8, 12, 16):
            lower = (size-1)*(2*s-5)
            controls.append((q, s, *cells(witness), lower))
    print("largest unquantized round trip error", round_trip)
    assert round_trip < 1e-9
    return tests, controls


if __name__ == "__main__":
    tests, controls = run()
    for name, head, rows in (("tests.csv", TESTS, tests),
                             ("controls.csv", CONTROLS, controls)):
        with (ROOT/name).open("w", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(head)
            out.writerows(rows)
        print(name, len(rows))
