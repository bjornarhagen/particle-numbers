"""Independent XOR audit. No imports from the gate simulator. Writes stdout only."""
import math
import numpy as np

M = 16384
START = 524288
TAU = math.tau
SIGNS = [(1, 1), (1, -1), (-1, 1), (-1, -1)]


def expand(s, h):
    # Denominator 50, mode -5 first.
    a = [24*s+32j*s, 15j*s, 10, 15j*s, -24*s+32j*s]
    b = [9*h+12j*h, 0, 0, 5, 0, 0, -9*h+12j*h]
    return np.convolve(a, b)


def check_sources():
    ref = None
    for s, h in SIGNS:
        c = expand(s, h)
        # All products, squares and sums are exactly representable integers.
        observations = ((c*c.conj()).tolist(), np.correlate(c, c, 'full').tolist())
        if ref is None:
            ref = observations
        assert observations == ref
        bad = c.copy()
        bad[0] *= -1
        assert np.array_equal(bad*bad.conj(), c*c.conj())
        assert not np.array_equal(np.correlate(bad, bad, 'full'), ref[1])
        speed2 = sum(j*j*abs(v)/50 for j, v in enumerate(c, -5))
        assert speed2 < 900
        for tick in (0, 1):
            p = c.copy()
            p[::2] *= (-1j)**tick
            r = np.roots(p[::-1])
            assert min(abs(abs(r)-1)) > 1e-5
            print("signs", s, h, "tick", tick, "numerical root check", int(sum(abs(r)<1))-5)
    print("All 11 powers and all 21 lags identical. Broken sign rejected.")


def signals(n):
    x = TAU*np.arange(n)/n
    a = 3*np.cos(x)
    b = (32*np.cos(2*x)-24*np.sin(2*x))/5
    c = (24*np.cos(3*x)-18*np.sin(3*x))/5
    # Even part minus i times odd part. Independently verify direct Fourier sum.
    out = []
    for s, h in SIGNS:
        f = (1-s*h*a*c+s*a+h*c) + 1j*(s*b+s*h*b*c)
        modes = expand(s, h)/50
        modes[::2] *= -1j
        exact = sum(z*np.exp(1j*k*x) for k, z in enumerate(modes, -5))
        assert np.max(abs(f-exact)) < 1e-10
        out.append(f/abs(f))
    return np.array(out), np.exp(2j*x)


def launches(n, planar):
    x, y = signals(n)
    f = x[:, :, None]*y[None, None, :]
    if planar:
        u = np.angle(f)/TAU % 1.
        raw = np.stack([np.roll(u, -1, axis=j)-u for j in (1, 2)])
        assert np.min(abs(abs(raw)-.5)) > 1e-11
        return n*((raw < -.5).astype(float)-(raw > .5).astype(float))
    # For full steps the x component is independent of y, and conversely.
    # Verify that identity against the full square before using it.
    out = []
    for axis in (1, 2):
        v = np.angle(np.roll(f, -1, axis=axis)*f.conj())/TAU
        assert np.max(abs(v)) < .5-1e-11
        assert np.max(np.ptp(v, axis=3-axis)) < 1e-12
        out.append(v[:, :, 0] if axis == 1 else v[:, 0, :])
    return n*np.array(out)


def contour(z):
    # Crossing count on the negative ray. No principal-angle sum.
    p, q = z, np.roll(z, -1, axis=-1)
    det = (p.conj()*q).imag
    down = (p.imag > 0) & (q.imag <= 0) & (det > 0)
    up = (q.imag > 0) & (p.imag <= 0) & (det < 0)
    assert np.min(abs(p)) > 1e-12
    assert np.max(abs(np.angle(p.conj()*q))) < np.pi-1e-8
    return (down.sum(axis=-1)-up.sum(axis=-1)).tolist()


def spot(g, n, k):
    # Only for comparing transient samples after literal propagation.
    s = .25*np.cos(TAU*np.arange(n)/n)
    eig = (.5+s[:, None]+s) if g.ndim == 4 else .75+s
    spec = np.fft.fftn(g, axes=tuple(range(2, g.ndim)))
    cur = np.mean(spec.real*eig**k, axis=tuple(range(2, g.ndim)))
    return np.concatenate((cur, k*cur/M))


def literal(n, planar):
    g = launches(n, planar)
    h = np.zeros((4, 4) + ((n+2, n+2) if planar else (n+2,)))
    mid = (slice(None), slice(None))+(slice(1, -1),)*(h.ndim-2)
    here = (slice(None), slice(None))+(1,)*(h.ndim-2)
    h[mid][:2] = g
    j = np.empty_like(h)
    samples = np.empty((4, 4, M))
    tests = {}
    for k in range(START+M):
        if k in (3, 127, 1024, 8192):
            tests[k] = h[here].copy()
        if k >= START:
            samples[:, :, k-START] = h[here]
        if k == START+M-1:
            break
        r = j[mid]
        if planar:
            h[:, :, 0, :] = h[:, :, -2, :]
            h[:, :, -1, :] = h[:, :, 1, :]
            h[:, :, :, 0] = h[:, :, :, -2]
            h[:, :, :, -1] = h[:, :, :, 1]
            np.add(h[:, :, 2:, 1:-1], h[:, :, :-2, 1:-1], out=r)
            r += h[:, :, 1:-1, :-2]
            r += h[:, :, 1:-1, 2:]
            r += 4*h[mid]
        else:
            h[:, :, 0] = h[:, :, -2]
            h[:, :, -1] = h[:, :, 1]
            np.add(h[:, :, :-2], h[:, :, 2:], out=r)
            r += 6*h[mid]
        r *= .125
        r[2:] += r[:2]/M
        h, j = j, h
    a, b, u, v = samples
    # Same contact using complex exponentials and no intermediate decoding.
    x, y = np.exp(TAU*1j*u), np.exp(TAU*1j*v)
    raw = 1/1024.-2+(x+y).real + 1j*(a*x+b*y).imag/32
    wire = raw*np.exp(-TAU*1j*np.arange(M)/M)
    got = contour(wire)
    assert got == [0, 1, 1, 0]
    print("literal", n, "cuts" if planar else "steps", got)
    for k, v in tests.items():
        assert np.max(abs(v-spot(g, n, k))) < 1e-9
    # Predictions checked only after producing the entire ring.
    ref = np.array([[-1, 2, -2, 1], [2, 2, 2, 2]])[:, :, None]
    t = np.arange(M)/M
    ideal = 1/1024-2+np.cos(TAU*ref*t).sum(0)+1j*(ref*np.sin(TAU*ref*t)).sum(0)/32
    error = np.max(abs(ideal-raw))
    assert error < 1e-7
    print("max contact error %.3g, four transient checks passed" % error)
    return wire


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    check_sources()
    cuts = literal(40, True)
    steps = literal(256, False)
    assert np.max(abs(cuts-steps)) < 1e-7
    print("Both local recurrences agree to 1e-7 over all four complete output rings.")
