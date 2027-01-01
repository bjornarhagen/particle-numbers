"""Independent audit of the wave estimates, with a displacement-based solver."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import isqrt

import numpy as np


def root_ceiling(n):
    return isqrt(n - 1) + 1


def budget(depth, cap):
    t = depth
    n = cap**(depth + 1)
    old = root_ceiling((24*t*t)**2 * (30*t)**depth * n)
    proposed = max(16*t, root_ceiling((33 + 8*t)*n))
    # Check the initial, looser prediction with its ceiling taken last.
    simple = max(16*t*t, root_ceiling(121*t**5*n))
    x0 = Q(46, 15) * (1 + Q(15*t, 4)) * Q(t**4, simple**2)
    assert x0 < 1 and Q(15*n, 8) * x0 / (1-x0) <= Q(25, 96)
    assert proposed <= simple <= old
    b0 = Q(80*t**4 * (16*t)**depth, old**2) * Q(15, 8)**(depth+1) * n
    assert b0 <= Q(25, 96)
    r = Q(4*t, proposed)
    e = Q(1, proposed)
    assert r <= Q(1, 4)
    # Bootstrap on the domain x-t >= -1.
    assert 1 + 14*e*t*r <= Q(5, 4)
    assert 4*e*t/r + 14*e*t*r <= Q(5, 4)
    assert 1 + 2*e*t*r <= Q(33, 32)
    assert Q(16, 5) + 4*e*t*r <= Q(16, 5) + Q(1, 16)
    assert Q(33, 32) + Q(16, 5) + Q(1, 16) < Q(9, 2)
    # Sum source bounds before and after simplification.
    pulse = Q(23, 8)
    first = Q(3, 4)*Q(5, 4)**2 * (1-r**(2*t))/(1-r*r)
    second = Q(t, 2) * Q(9, 2)*Q(2, 15)
    x = pulse * e**2 * (Q(5, 4) + Q(3*t, 10))
    assert pulse * e**2 * (first + second) <= x
    assert x*n <= Q(1, 9)
    x_max = pulse * Q(1, (16*t)**2) * (Q(5, 4) + Q(3*t, 10))
    assert x <= x_max <= Q(713, 40960)
    assert Q(15, 8)*x_max/(1-x_max) < Q(1, 30)
    b = Q(15*n, 8) * x/(1-x)
    assert b <= Q(15, 64)

    def gain(den):
        return Q(4*den)**depth * Q(15*cap, 8)**(depth+1)

    return old, proposed, gain(old), gain(proposed), b0, b


def exact_checks():
    # Derivative squared maximum at s=(1±1/sqrt(3))/2.
    assert Q(16)*sum(Q(c, k+1) for k, c in enumerate([0, 0, 1, -2, 1])) == Q(8, 15)
    assert Q(256, 27) < Q(16, 5)**2
    ns = list(range(1, 65)) + [100, 1000]
    for t, n in product(range(1, 33), ns):
        budget(t, n)
    print("Exact budget tests", 32*len(ns))
    for t, cap, old0, margin, margin_new in [
        (1, 2, 263, '1.62e-5', '4.07e-4'),
        (2, 3, 29930, '9.39e-14', '7.76e-8'),
        (3, 3, 1659817, '8.17e-25', '1.47e-11'),
        (4, 5, 309114038, '1.41e-42', '3.87e-19'),
        (8, 10, 161152179145731721, '2.80e-155', '1.78e-61'),
    ]:
        old, new, g0, g, b0, b = budget(t, cap)
        assert old == old0 and Q(margin) < (Q(1, 2)-b0)/g0
        assert Q(margin_new) < (Q(1, 2)-b)/g
        print(f"T={t}, N={cap}, D={old}->{new}, G={float(g0):.6g}->{float(g):.6g}, "
              f"new scaled error <= {float(b):.8g} (rounded), "
              f"new area margin {float((Q(1, 2)-b)/g):.6g}, gain ratio {float(g0/g):.6g}")

    # Sign characters, including changing the sign on an identically zero launch.
    cases = 0
    for t in range(1, 10):
        for signs in product((-1, 1), repeat=t+1):
            tau = signs[0]
            for s in signs[1:]:
                inherited = tau*s
                assert inherited*s == tau and inherited*tau == s
                tau = inherited
            cases += 1
    print("Sign patterns", cases)
    # Cone slices in (xi,eta). Intersection with either source strip.
    highest = [Q(0)]*5
    for i in range(1, 5):
        for x, y in product(range(-8, 17), range(-40, 9)):
            xi = Q(x, 8)
            z = 2*i+Q(y, 8)
            if xi > z:
                continue
            left = max(0, -xi)/2
            forward = max(0, z-max(xi, 2*i-2))/2
            reaction = max(0, z-max(xi, 2*i))/2
            width = max(0, min(0, z)-xi)
            area = width*max(0, z-max(xi, 2*i-2))/2
            highest = list(map(max, highest, (left, forward, reaction, area, width)))
    print("Cone maxima", *(str(q) for q in highest))
    assert highest == [Q(1, 2), Q(3, 2), Q(1, 2), Q(3, 2), 1]


def bump(x):
    z = np.clip(x, 0., 1.)
    return (4*z*(1-z))**2


def slope(x):
    z = np.clip(x, 0., 1.)
    return 32*z*(1-z)*(1-2*z)


def simulate(n, den, amplitudes, order=None):
    """Leapfrog updates of displacements minus the free waves, dt=dx."""
    tmax = len(amplitudes) - 1
    h = 1/n
    e = 1/den
    x = np.arange(-(tmax+3)*n, (3*tmax+3)*n + 1) * h
    starts = 2*np.arange(tmax)
    if order is not None:
        starts = starts[list(order)]
    y = x[None, :] - starts[:, None]
    v_amp = np.asarray(amplitudes[1:])[:, None]
    w = np.zeros((1+2*tmax, len(x)))
    prev = np.zeros_like(w)
    rhs = np.zeros_like(w)
    grad = np.zeros((tmax+1, len(x)))
    inter = np.zeros_like(grad)
    grid_t = tmax*n

    def derivative(z):
        return (z[..., 2:] - z[..., :-2]) * (n/2)

    for it in range(grid_t + 1):
        t = it*h
        u = w[1:tmax+1]
        v = v_amp*bump(y+t) + w[tmax+1:]
        inter[:-1] = e*u*v
        free = amplitudes[0]*bump(t-x)
        grad[:, 1:-1] = derivative(w[:tmax+1])
        grad[0] += free
        q = grad - inter
        rhs[:tmax+1, 1:-1] = -derivative(inter)
        rhs[1:tmax+1] += e*v*q[:-1]
        rhs[tmax+1:] = e*u*q[:-1]
        if it == 0:
            assert not np.any(rhs)
            start_energy = h*((free*free).sum() + ((v_amp*slope(y))**2).sum())
        nxt = np.zeros_like(w)
        nxt[:, 1:-1] = (w[:, :-2] + w[:, 2:] - prev[:, 1:-1]
                        + h*h*rhs[:, 1:-1])
        if it < grid_t:
            prev, w = w, nxt
    assert not np.any(nxt[:, :2]) and not np.any(nxt[:, -2:])
    velocity = (nxt-prev) * (n/2)
    p = -velocity[:tmax+1]
    p[0] += free
    a = v_amp*slope(y+t) + velocity[tmax+1:]
    b = v_amp*slope(y+t)
    b[:, 1:-1] += derivative(w[tmax+1:])
    final_energy = (h/2)*sum((z*z).sum() for z in (q, p, a, b))
    mask = (x>=tmax-1) & (x<=tmax)
    factor = (-4*den)**tmax * (15/8)**(tmax+1)
    result = np.trapezoid(p[-1, mask], dx=h)*factor
    return result, abs(final_energy-start_energy), p, q, v, w


def numerical_checks():
    print("Stress tests at epsilon=1/16, raw sign inferred from normalized answer")
    for t in (1, 2, 3):
        for n in (64, 128):
            val, drift, *_ = simulate(n, 16, [1]*(1+t))
            print(f"T={t} n={n} area={val:.9f} energy error={drift:.2e}")
            assert abs(val-1) < .005
    for den in budget(2, 3)[:2]:
        m = np.array([3, -2, 2])
        norm = 3**3
        err = float('inf')
        for n in (64, 128, 256):
            val, drift, p, q, v, w = simulate(n, den, m/3)
            print(f"D={den} n={n} calibrated={val*norm:.10f} energy error={drift:.2e}")
            assert abs(val*norm+12) < err
            err = abs(val*norm+12)
        assert err < .05
        late, _, p2, q2, v2, w2 = simulate(n, den, m/3 * [1, 1, -1])
        assert abs(norm*(val+late)) < 1e-9
        for array, changed in [(p, p2), (q, q2), (v, v2)]:
            assert np.array_equal(array[:-1], changed[:-1])
            assert np.array_equal(array[-1], -changed[-1])
        assert np.array_equal(w[:2], w2[:2]) and np.array_equal(w[2], -w2[2])
        reverse = simulate(n, den, [1., 1., 1.], order=(1, 0))[0]
        assert abs(reverse) < .01
        for j in range(3):
            amps = m/3
            amps[j] = 0
            vanished = simulate(64, den, amps)
            assert np.max(np.abs(vanished[2][-1])) == 0 and vanished[0] == 0
        print(f"D={den} reversed={reverse:.12g} one sign and three zero controls passed")


    # Relative calibration independent of small amplitude factors.
    for t in (1, 2, 3, 4):
        widths = [0, 3, 9, 20]
        errs = []
        for k in widths:
            amplitudes = [(-1.)**j * 2.**(-k) for j in range(t+1)]
            ideal = np.prod(amplitudes)
            scaled = simulate(64, 16*t, amplitudes)[0]
            errs.append(abs(scaled/ideal-1))
            assert abs(scaled/ideal-1) < 1/30
        print(f"T={t}, D={16*t}, amplitude exponents {widths}, "
              f"largest relative area error {max(errs):.7g}")

    permuted = 0
    for depth in (2, 3, 4):
        for order in permutations(range(depth)):
            val, _, p, q, _, _ = simulate(32, 16, [1.]*(depth+1), order=order)
            if order == tuple(range(depth)):
                assert abs(val-1) < 0.01
                continue
            first = next(k+2 for k in range(depth-1) if order[k] > order[k+1])
            assert np.max(np.abs(p[first:])) == 0
            assert np.max(np.abs(q[first:])) == 0 and val == 0
            permuted += 1
    print("All nontrivial permutations gave exact numerical zero", permuted)

    # Free transport with centered initial slopes and two half updates.
    for n in (32, 64, 128, 256):
        x = np.arange(-n, 3*n+1)/n
        g = bump(x)
        derivative = n*(np.roll(g, -1)-np.roll(g, 1))/2
        v = g.copy()
        for _ in range(2*n):
            v += derivative/(2*n)
            derivative = np.roll(derivative, -1)
            v += derivative/(2*n)
        second = np.roll(g, -1) - 2*g + np.roll(g, 1)
        formula = np.roll(g + second/4, -2*n) - second/4
        assert np.array_equal(v, formula)
        shadow = (x>0) & (x<1)
        print(f"Split free displacement n={n}, residual peak "
              f"{np.max(np.abs(v[shadow])):.9g} agrees with telescoping formula")


if __name__ == "__main__":
    exact_checks()
    numerical_checks()
