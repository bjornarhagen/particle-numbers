"""Count real growing modes of the radial, rotating, leapfrog solution."""
import math

import numpy as np


def _bordered(a, b, c, v):
    """Inertia of the 2-field matrix plus vvᵀ, by bordering with a single −1."""
    # All spatial neighbor blocks are −I after multiplying by h². The final
    # scalar couples to the second field at each node. Eliminate nodes in order.
    negatives = 0
    border = -1.
    A = B = C = x = y = 0.
    for i, j, k, w in zip(a.tolist(), b.tolist(), c.tolist(), v.tolist()):
        p, q, s = i-A, j-B, k-C
        det = p*s-q*q
        if det == 0:
            raise ArithmeticError("Singular radial pivot at zero growth")
        negatives += 1 if det < 0 else 2*int(p+s < 0)
        A, B, C = s/det, -q/det, p/det
        y += w
        dx, dy = A*x+B*y, B*x+C*y
        border -= x*dx+y*dy
        x, y = dx, dy
    if abs(border) < 1e-10 or not math.isfinite(border):
        raise ArithmeticError("Unresolved constrained zero mode")
    return negatives + int(border < 0) - 1


def _inertia(a, b, c, d, k):
    """Count negative directions after eliminating the negative phase block."""
    # Block [[p,q,r],[q,s,t],[r,t,u]]. The radial coupling is diag(−1,−1,+1).
    # A,...,F are the six independent entries of the last block inverse.
    A = B = C = D = E = F = 0.
    negatives = 0
    for i, j, l, m in zip(a.tolist(), b.tolist(), c.tolist(), d.tolist()):
        p, q, r = i-A, j-B, C
        s, t, u = l-D, k+E, -m-F
        A, B, C = s*u-t*t, r*t-q*u, q*t-r*s
        D, E, F = p*u-r*r, q*r-p*t, p*s-q*q
        det = p*A+q*B+r*C
        if det == 0 or not math.isfinite(det):
            raise ArithmeticError("Singular radial pivot at positive growth")
        # det(z I + block) has three real roots. Sign changes in its
        # coefficients, ignoring zeros, count the negative eigenvalues.
        sign = False
        for coefficient in (p+s+u, A+D+F, det):
            if coefficient:
                negatives += (coefficient < 0) != sign
                sign = coefficient < 0
        A, B, C = A/det, B/det, C/det
        D, E, F = D/det, E/det, F/det
    return negatives-len(a)


def growth(r, f, w, dt):
    """Return constrained negative count and fastest positive real rate, or 0.

    r and f contain interior points only. The frequency parameter w in the
    stationary equations is 2 sin(theta/2)/dt for the discrete rotation.
    """
    u, v = f
    h2 = r[0]**2
    g = 4.5
    theta = 2*math.asin(w*dt/2)
    cosine, twice = math.cos(theta), 2*math.sin(theta)/dt
    a = 2+h2*(3*u*u+g*v*v-1)
    b = h2*(2*g*u*v)
    d = 2+h2*(1-g*(1-u*u)+16*v*v-w*w)
    c = d+h2*32*v*v
    # A strictly positive zero mode rV makes the phase matrix nonnegative.
    phase = r*v
    residual = d*phase
    residual[1:] -= phase[:-1]
    residual[:-1] -= phase[1:]
    if (cosine <= 0 or not np.all(phase > 0) or
            abs(residual).max() > 1e-9*h2*abs(phase).max()):
        raise ValueError("Expected a nodeless stationary profile and cos(theta) > 0")
    # At zero growth the phase inverse diverges only on rV. Its product
    # with the coupling squared has a finite rank-one limit on that mode.
    border = r[0]*twice*phase/math.sqrt(cosine*np.dot(phase, phase))
    count = _bordered(a, b, c, border)
    if count == 0:
        return 0, 0.

    def remaining(rate):
        x = h2*(2*math.sinh(rate*dt/2)/dt)**2
        k = h2*twice*math.sinh(rate*dt)/dt
        return _inertia(a+x, b, c+cosine*x, d+cosine*x, k)

    # On a phase eigenvector of eigenvalue m >= 0, the added term varies as
    # X(1+dt² X/4)/(m+cos(theta) X). It is nondecreasing, while the diagonal
    # increases strictly. Each negative direction therefore crosses once.
    lo, hi = 0., 1.
    if count < 0 or remaining(hi) != 0:
        raise ArithmeticError("Growth rate outside the tested bracket")
    while hi-lo > 1e-10:
        mid = (lo+hi)/2
        left = remaining(mid)
        if not 0 <= left <= count:
            raise ArithmeticError("Inconsistent inertia for positive rate")
        if left:
            lo = mid
        else:
            hi = mid
    return count, (lo+hi)/2


def controls():
    """Check the elimination rules and predicted rates against dense matrices."""
    rng = np.random.default_rng(17)
    for n in (1, 3, 9):
        radial = np.diag(-np.ones(n-1), 1)+np.diag(-np.ones(n-1), -1)
        zero = np.zeros((n, n))
        for _ in range(10):
            a, b, c, v = rng.normal(size=(4, n))
            d = 2+rng.random(n)
            k = rng.random()
            p, q, s = radial+np.diag(a), np.diag(b), radial+np.diag(c)
            full = np.block([[p, q], [q, s+np.outer(v, v)]])
            assert _bordered(a, b, c, v) == np.sum(np.linalg.eigvalsh(full) < 0)
            t = k*np.eye(n)
            full = np.block([[p, q, zero], [q, s, t], [zero, t, -radial-np.diag(d)]])
            assert _inertia(a, b, c, d, k) == np.sum(np.linalg.eigvalsh(full) < 0)-n

    # Check the whole calculation against a one-step map in rotating axes.
    # Synthetic coefficients satisfy the phase zero mode only. No actual
    # stationary or dynamical solutions are taken from these test cases.
    n, h, w, dt = 8, 2., .99, .1
    r = h*np.arange(1, n+1)
    lap = (np.eye(n, k=1)+np.eye(n, k=-1)-2*np.eye(n))/h**2
    zero = np.zeros_like(lap)
    theta = 2*math.asin(w*dt/2)
    c, s = math.cos(theta), math.sin(theta)
    rot = np.kron([[1., 0, 0], [0, c, s], [0, -s, c]], np.eye(n))
    identity = np.eye(3*n)
    for scale, expected in ((.1, 0), (.3, 1)):
        v = scale/np.cosh(r/6)
        u = np.sqrt(1-(1-w*w+16*v*v-(lap@(r*v))/(r*v))/4.5)
        p = np.diag(3*u*u+4.5*v*v-1)-lap
        q = np.diag(9*u*v)
        d = np.diag(1-4.5*(1-u*u)+16*v*v)-lap
        block = np.block([[p, q, zero], [q, d+np.diag(32*v*v), zero], [zero, zero, d]])
        step = np.block([[rot@(2*identity-dt**2*block), -rot@rot],
                         [identity, np.zeros_like(identity)]])
        values = np.linalg.eigvals(step)
        # Exclude roundoff splitting of the neutral double eigenvalue at 1.
        real = values.real[(abs(values.imag) < 1e-9) & (values.real > 1+1e-5)]
        count, rate = growth(r, (u, v), w, dt)
        assert count == len(real) == expected
        assert abs(rate-math.log(max(real, default=1.))/dt) < 1e-8
