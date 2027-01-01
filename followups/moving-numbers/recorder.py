"""Reciprocal recorder checks. Run python3 -B recorder.py with NumPy."""
from fractions import Fraction as Q
from math import sqrt

import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def constant(t):
    return Q(8, 3)*t**3+Q(4, 3)*t**4+Q(1, 15)*t**5


def check_bounds(t, e):
    assert e**2*(4*t*t+Q(8, 3)*t**3) < 1
    assert e**2*t**4/3 < 1
    assert Q(4, 3)*e**2*t**3 < Q(4, 5)  # |g'| <= 16/5


def phi(x):
    y = np.clip(x, 0, 1)
    return 16*y*y*(1-y)**2


def overlap(x):
    # Exact polynomial integral after mapping [|x|,1-|x|] onto [0,1].
    h = np.maximum(0, 1-2*np.abs(x))
    return 256*h**5*((1-h)**2/30+(1-h)*h**2/70+h**4/630)


def step(y, rhs, h):
    a = rhs(y)
    b = rhs(y+h/2*a)
    c = rhs(y+h/2*b)
    d = rhs(y+h*c)
    return y+h/6*(a+2*(b+c)+d)


def pulse_run(n, coupling, stiffness=0, metric=False, sign=1, end=1, amp=1):
    """Central differences on the first-order PDE, RK4 with dt=dx=1/n."""
    x = np.arange(-10*n, 10*n)/n
    # RK4 stencil reaches at most 4 cells per step. No boundary values enter.
    assert 1+1/n+4*end < 10

    def derivative(a):
        return (np.roll(a, -1)-np.roll(a, 1))*(n/2)

    f = amp*phi(-x)
    g = sign*phi(x)
    dg = derivative(g)
    zero = np.zeros_like(x)
    y = np.array([f, f, g, dg, -dg, zero, zero])

    def strain_rhs(y):
        q, p, v, a, b, w, r = y
        e = coupling
        return np.array([-derivative(p)-e*(v*r+a*w), -derivative(q), a,
                         -derivative(b)+e*w*q, -derivative(a), r,
                         e*v*q-stiffness*w])

    def metric_rhs(y):
        P, J, v, a, b, z, d = y
        alpha = coupling
        return np.array([-derivative(J)+alpha*(a*d-stiffness*v*z), -derivative(P),
                         a, -derivative(b)-alpha*d*P, -derivative(a),
                         d+alpha*v*P, -stiffness*z])

    def energy(y):
        return (np.sum(y[[0, 1, 3, 4, 6]]**2)+stiffness*np.sum(y[5]**2))/(2*n)

    rhs = metric_rhs if metric else strain_rhs
    initial = energy(y)
    drift = 0.0
    for _ in range(n*end):
        y = step(y, rhs, 1/n)
        drift = max(drift, abs(energy(y)-initial))
    recorded = y[5 if metric else 6]/coupling
    local = (y[6]**2+stiffness*y[5]**2).sum()/(2*n)
    error = np.max(np.abs(recorded-sign*amp*overlap(x)))
    return recorded, (recorded[10*n], error, drift, local)


def flat_test(e):
    # In the constant observation cone q=1-e*v*w and both spatial gradients vanish.
    def rhs(y):
        v, a, w, r = y
        q = 1-e*v*w
        return np.array([a, e*w*q, r, e*v*q])
    y = np.array([1., 0., 0., 0.])
    for _ in range(256):
        y = step(y, rhs, 1/256)
    return 1-y[3]/e


def receiver_tests():
    # Exact scale and margin for the continuum calculation.
    area = 16*(Q(1, 3)-Q(1, 2)+Q(1, 5))
    mean = area*area/2
    limit = constant(1)/64
    assert mean == Q(32, 225)
    assert limit/mean == Q(915, 2048)
    assert (mean-limit)/8 == Q(1133, 115200)
    assert (mean/2-limit)/8 == Q(109, 115200)
    assert (limit+Q(1, 384))/mean == Q(1905, 4096)
    assert (limit+Q(1, 384))*Q(315, 128) == Q(2667, 16384)

    print("receiver columns: capacity, inputs, output velocity, scaled, transferred energy")
    n = 128
    for N, a, b in ((1, 1, 1), (1, -1, 1), (2, 2, -1), (2, 0, 2),
                    (5, 5, 5), (5, -4, -3), (5, 1, -1)):
        e = 1/(8*N)
        record, _ = pulse_run(n, e, sign=b/N, amp=a/N)
        # Integrate by the trapezoid rule over the one-unit pickup interval.
        r = e*record[10*n-n//2:10*n+n//2+1]
        weights = np.ones_like(r)/n
        weights[[0, -1]] *= 0.5
        received = np.sum(weights*r)
        # Exchange the uniform component with a resting unit mass.
        after = r-received
        assert abs(np.sum(weights*after)) < 1e-12
        assert abs(np.sum(weights*(r*r-after*after))-received**2) < 1e-12
        scaled = 225*N**3/4*received
        assert abs(scaled-a*b) <= float(limit/mean)+0.001
        assert round(scaled) == a*b
        print(N, a, b, *(f"{z:.9g}" for z in (received, scaled, received**2/2)))


def main():
    check_bounds(1, Q(1, 4))
    check_bounds(2, Q(1, 16))
    assert constant(1) == Q(61, 15) and constant(2) == Q(224, 5)
    assert Q(256, 630) == Q(128, 315)
    print("free center", Q(128, 315), "initial continuum energy", Q(1664, 315))
    print("strain columns: epsilon, n, center, maximum profile error, peak energy drift, detector energy")
    fine = {}
    for e in (1/4, 1/8, 1/16):
        history = []
        for n in (64, 128, 256):
            record, stats = pulse_run(n, e)
            history.append(np.array(stats[:2]))
            print(e, n, *(f"{x:.9g}" for x in stats))
        assert np.max(np.abs(history[-1]-history[-2])) < 0.001
        assert stats[1] < float(constant(1))*e**2
        fine[e] = record
        loss = flat_test(e)
        assert loss >= e*e/24
        print("flat deficit", f"{loss:.9g}", "deficit/epsilon^2", f"{loss/e**2:.9g}")

    e = 1/16
    missing, _ = pulse_run(128, e, sign=0)
    negative, _ = pulse_run(256, e, sign=-1)
    assert np.max(np.abs(missing)) == 0
    assert np.max(np.abs(negative+fine[e])) < 1e-12
    print("missing and sign-reversed pulse checks passed")
    hold_stats = []
    for n in (128, 256):
        held, stats = pulse_run(n, e, end=2)
        hold_stats.append(np.array(stats[:2]))
        assert stats[1] < float(constant(2))*e**2
        print("time 2", n, *(f"{x:.9g}" for x in stats))

    assert np.max(np.abs(hold_stats[0]-hold_stats[1])) < 0.001
    k = 1/64
    loaded_stats = []
    for n in (128, 256):
        unloaded, stats = pulse_run(n, 1, metric=True)
        print("unloaded metric", n, *(f"{x:.9g}" for x in stats))
        assert stats[3] == 0
        loaded, stats = pulse_run(n, 1, stiffness=k, metric=True)
        dual, other = pulse_run(n, sqrt(k), stiffness=k)
        loaded_stats.append(np.array(stats[:2]))
        mismatch = np.max(np.abs(loaded-dual))
        assert mismatch < 1e-12 and abs(other[3]-stats[3]) < 1e-12
        assert 0 < stats[1] < (1/6+float(constant(1)))*k
        print("loaded metric", n, *(f"{x:.9g}" for x in stats),
              "mapped difference <1e-12")
    assert np.max(np.abs(loaded_stats[0]-loaded_stats[1])) < 0.001
    print("post-test diagnostic: strain vs unloaded on the same grid at epsilon=1/16")
    for n in (128, 256, 512):
        free, fstats = pulse_run(n, 1, metric=True)
        weak, wstats = pulse_run(n, e)
        print(n, "center difference", f"{weak[10*n]-free[10*n]:.9g}",
              "max difference", f"{np.max(np.abs(weak-free)):.9g}",
              "unloaded error", f"{fstats[1]:.9g}",
              "raw strain error", f"{wstats[1]:.9g}")


    receiver_tests()


if __name__ == "__main__":
    main()
