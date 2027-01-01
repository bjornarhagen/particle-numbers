"""Free mechanical chain, exact integer controls and two independent refinements.

Run python3 -B verify.py with assertions enabled. Uses only the standard library.
"""
from fractions import Fraction as Q
from math import copysign, fsum

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def elastic(g):
    if abs(g) >= 1:
        return copysign(1.0, g)
    return 0.5*g*(3 - g*g)


def elastic_energy(g):
    if abs(g) >= 1:
        return abs(g) - 3/8
    return g*g*(0.75 - 0.125*g*g)


def slack(g, k=8):
    x = abs(g)
    if x <= 1 - 1/k:
        return 0.0
    if x >= 1:
        return copysign(1.0, g)
    z = 1+k*(x-1)
    return copysign(z*z*(3 - 2*z), g)


def slack_energy(g, k=8):
    x = abs(g)
    if x <= 1 - 1/k:
        return 0.0
    if x >= 1:
        return x - 1 + 0.5/k
    z = 1+k*(x-1)
    return (1.0 - 0.5*z)*z*z*z/k


def narrow(g):
    return slack(g, 16)


def weak(g):
    return 0.99999*narrow(g) + 0.00001*elastic(g)


CAP = 480/8080
CUBIC = 8080**2/24**3


def clipped(g):
    if abs(g) >= CAP:
        return copysign(1.0, g)
    return g*(1/6+CUBIC*g*g)


def clipped_energy(g):
    x = min(abs(g), CAP)
    return x*x*(1/12+CUBIC*x*x/4)+(abs(g)-x)


POTENTIAL = {
    clipped: clipped_energy,
    elastic: elastic_energy,
    slack: slack_energy,
    narrow: lambda g: slack_energy(g, 16),
    weak: lambda g: 0.99999*slack_energy(g, 16) + 0.00001*elastic_energy(g),
}
# Edges at launch, final observation tick, target reference and coefficients.
CASES = {
    "empty": ((), (), 17, (0, 0)),
    "single": ((-5,), (), 17, (1, 0)),
    "pair": ((-5,), (5,), 17, (2, 1)),
    "packed": ((-5, -6, -7), (5, 6, 7, 8, 9), 17, (8, 15)),
    "polynomial": ((-4, -7, -8), (6, 9, 10), 17, (6, 2, 5, 2)),
    "short": ((-5,), (5,), 9, (2, 1)),
    "distant": ((-32,), (32,), 36, (2, 1)),
}
COST = {"verlet": 0, "gap_rk4": 0, "integer": 0}


def initial(name, radius, t):
    left, right, _, _ = CASES[name]
    assert t in (-1, 0)
    return [sum(i > edge - t for edge in right) - sum(i <= edge + t for edge in left)
            for i in range(-radius, radius+1)]


def differences(values):
    return [b-a for a, b in zip(values, values[1:])]


def read(totals):
    return (totals[0],) + tuple((x-totals[0])/2 for x in totals[1:])


def accumulate(totals, values):
    for i, x in enumerate(values):
        totals[i] += x


def integer(name, radius):
    """Exact control using the clipped, rounded impulse in original grid units."""
    m = 8080
    _, _, end, target = CASES[name]
    old, q = [[m*x for x in initial(name, radius, t)] for t in (-1, 0)]
    totals = [0]*len(target)
    for t in range(end+1):
        accumulate(totals, differences(q[radius-1:radius+len(target)]))
        if t == end:
            break
        new = [2*u-v for u, v in zip(q, old)]
        for i, d in enumerate(differences(q)):
            assert d % m == 0
            z = min(abs(d), 480)
            den = 24**3
            kick = (z*(4*24**2+z*z)+den//2)//den
            if d < 0:
                kick = -kick
            assert kick == m*elastic(d/m) == m*slack(d/m)
            new[i] += kick
            new[i+1] -= kick
        old, q = q, new
    COST["integer"] += 2*radius*end
    result = read([Q(x, m) for x in totals])
    assert result == target
    return result


def acceleration(q, force):
    impulses = [0.0] + [force(y-x) for x, y in zip(q, q[1:])] + [0.0]
    return differences(impulses)


def verlet(name, radius, steps, force, centered=True):
    """Site positions and whole-step velocities. Reuse endpoint forces."""
    _, _, end, target = CASES[name]
    potential = POTENTIAL[force]
    dt = 1/steps
    old, q = [initial(name, radius, t) for t in (-1, 0)]
    a = acceleration(q, force)
    v = [x-y+(0.5*f if centered else 0) for x, y, f in zip(q, old, a)]
    totals = [0.0]*len(target)
    max_de = max_dp = 0.0
    for n in range(end*steps+1):
        if n % steps == 0:
            accumulate(totals, differences(q[radius-1:radius+len(target)]))
            energy = 0.5*fsum(x*x for x in v) + fsum(map(potential, differences(q)))
            momentum = fsum(v)
            if n == 0:
                e0, p0 = energy, momentum
            max_de = max(max_de, abs(energy-e0))
            max_dp = max(max_dp, abs(momentum-p0))
        if n == end*steps:
            break
        half = [x+0.5*dt*y for x, y in zip(v, a)]
        q = [x+dt*y for x, y in zip(q, half)]
        a = acceleration(q, force)
        v = [x+0.5*dt*y for x, y in zip(half, a)]
    COST["verlet"] += 2*radius*(end*steps+1)
    assert max_dp < 1e-10
    return read(totals), e0, p0, max_de, max_dp


def gap_rk4(name, radius, steps, force):
    """Independent gap equations, centered launch and classical RK4."""
    left, right, end, target = CASES[name]
    dt = 1/steps

    def curvature(g):
        w = [0.0] + list(map(force, g)) + [0.0]
        return [l+r-2*x for l, x, r in zip(w, w[1:], w[2:])]

    def shift(x, v, scale):
        return [a+scale*b for a, b in zip(x, v)]

    def combine(x, a, b, c, d):
        return [p+dt/6*(u+2*(v+w)+z) for p, u, v, w, z in zip(x, a, b, c, d)]

    g = [int(i in left or i in right) for i in range(-radius, radius)]
    prev = [int(i+1 in left or i-1 in right) for i in range(-radius, radius)]
    v = [x-y+z/2 for x, y, z in zip(g, prev, curvature(g))]
    totals = [0.0]*len(target)
    for n in range(end*steps+1):
        if n % steps == 0:
            accumulate(totals, g[radius-1:radius-1+len(target)])
        if n == end*steps:
            break
        k1 = curvature(g)
        v2 = shift(v, k1, dt/2)
        k2 = curvature(shift(g, v, dt/2))
        v3 = shift(v, k2, dt/2)
        k3 = curvature(shift(g, v2, dt/2))
        v4 = shift(v, k3, dt)
        k4 = curvature(shift(g, v3, dt))
        g = combine(g, v, v2, v3, v4)
        v = combine(v, k1, k2, k3, k4)
    COST["gap_rk4"] += 2*radius*(4*end*steps+1)
    return read(totals)


def delta(x, y):
    return max(abs(u-v) for u, v in zip(x, y))


def show(row):
    return " ".join(f"{x:.8f}" for x in row)


def short_bounds():
    # Check the exact rational inequalities used in the two proof variants.
    threshold = Q(15, 16)
    speed = Q(3, 4)
    assert speed**2/2 == Q(1, 4) + Q(1, 32)
    delay = threshold/speed + speed/2
    front = threshold/speed + 3*delay
    assert front == Q(49, 8)
    assert (7-front)**2 < threshold
    assert (7-front)**2 + 2*Q(49, 32) == Q(245, 64) < 4

    eta = Q(1, 100000)
    w = Q(1, 32) + eta
    assert Q(1, 2)+2*w < Q(11, 10)**2/2
    v = Q(751, 1000)
    assert Q(1, 4)+w+7*Q(11, 10)*eta < v*v/2
    drift, dv = 49*eta, 14*eta
    t0, span = Q(124, 100), Q(162, 100)
    assert v*t0 + drift < threshold
    assert 0 < (v-dv)/(1+eta) < span
    advance = v*span - (v-dv)**2/(2*(1+eta))
    assert 2*drift + advance < threshold
    lag = 7-t0-3*span
    assert lag == Q(9, 10)
    at_seven = 2*drift + 2*dv*lag + (1+eta)*lag**2
    assert at_seven < Q(812, 1000) < threshold
    assert 7*2*drift + Q(812, 1000) + 2*(Q(3, 2)+w) < Q(389, 100) < 4
    print("short-window rational inequalities passed")


def main():
    assert elastic(0.5) == 11/16 and slack(0.5) == 0.0
    for law in POTENTIAL:
        for x in range(-5, 6):
            assert law(x) == (x > 0) - (x < 0)
    # For a 29-link advance by t=36, some wait must be at most 36/29.
    tau = Q(36, 29)
    assert tau*(tau+Q(1, 8))/2 < Q(7, 8)
    # At edge -4 the quarter-tick bound gives a positive force deficit.
    r = Q(1, 4)
    assert (1-Q(3, 2)*(r/2+2*r*r))*r*r/2 == Q(5, 256)
    r = Q(1, 16)
    u = r/2+2*r*r
    assert u == Q(5, 128) < Q(480, 8080)
    assert u/6+Q(8080**2, 24**3)*u**3 < Q(1, 3)
    assert Q(2, 3)*r*r/2 == Q(1, 768)
    print("Integer controls in original grid units, normalized reader")
    for name in CASES:
        result = integer(name, 80 if name == "distant" else 40)
        print(name, *result)
    print("columns: subdivisions, readings, peak |E-E0| and |P-P0| at integer times")
    for name, force, centered in [
        ("packed", elastic, True),
        ("empty", elastic, True),
        ("single", elastic, True),
        ("pair", elastic, True),
        ("polynomial", elastic, True),
        ("packed", elastic, False),
        ("packed", slack, True),
        ("distant", slack, True),
    ]:
        radius = 80 if name == "distant" else 40
        results = {}
        for steps in (1, 2, 4, 8, 16, 32, 64, 128, 256):
            row, e0, p0, de, dp = verlet(name, radius, steps, force, centered)
            results[steps] = row
            if steps == 1:
                print(name, force.__name__, "centered" if centered else "backward",
                      "radius", radius, "E0", e0, "P0", p0)
                if centered:
                    assert row == CASES[name][3]
            if name == "distant" and steps >= 8:
                assert row == (0, 0)
            if name == "empty":
                assert row == (0, 0)
            print(steps, show(row), f"{de:.3e}", "<1e-10" if dp else "0")
        diff = delta(results[128], results[256])
        print(f"128 vs 256 max difference {diff:.8f}")
        assert diff < 0.01 and de < 0.001
        if name == "packed" and force is elastic and centered:
            large = verlet(name, 80, 256, force)[0]
            radius_diff = delta(large, results[256])
            print("radius 80", show(large), f"max difference {radius_diff:.8f}")
            departure = all(delta(results[k], (8, 15)) > 0.1 for k in (128, 256))
            assert departure and radius_diff < 0.01
            print("predicted departure", departure)
            print("convergence criteria", diff < 0.01 and radius_diff < 0.01)
        if centered and name in ("packed", "polynomial"):
            rk = gap_rk4(name, radius, 128, force)
            assert delta(rk, row) < 0.001
            print("RK4 128", show(rk), f"vs Verlet 256 max difference {delta(rk, row):.8f}")
    short_bounds()
    for force in (narrow, weak):
        print("short", force.__name__, "radius 40 centered, extra column is center sum")
        for steps in (1, 128, 256, 512):
            row, e0, p0, de, dp = verlet("short", 40, steps, force)
            center = row[0]+2*row[1]
            if steps == 1:
                assert row == (2, 1)
                print("E0", e0, "P0", p0)
            else:
                assert center <= (245/64 if force is narrow else 3.89)
            print(steps, show(row), f"{de:.3e}", "<1e-10" if dp else "0", f"{center:.8f}")
        rk = gap_rk4("short", 40, 256, force)
        assert delta(rk, row) < 0.001
        print("RK4 256", show(rk), f"vs Verlet 512 max difference {delta(rk, row):.8f}")
    print("packed clipped radius 40 centered")
    rows = {}
    for steps in (1, 128, 256, 512, 1024):
        row, e0, p0, de, dp = verlet("packed", 40, steps, clipped)
        rows[steps] = row
        if steps == 1:
            assert row == (8, 15)
            print(f"E0 {e0:.8f} P0 {p0}")
        print(steps, show(row), f"{de:.3e}", "<1e-10" if dp else "0")
    large = verlet("packed", 80, 1024, clipped)[0]
    rk = gap_rk4("packed", 40, 512, clipped)
    print("radius 80", show(large), f"max difference {delta(large, row):.8f}")
    print("RK4 512", show(rk), f"vs Verlet 1024 max difference {delta(rk, row):.8f}")
    departure = all(delta(rows[k], (8, 15)) > 0.1 for k in (512, 1024))
    converged = max(delta(other, row) for other in (rows[512], large, rk)) < 0.01
    print("predicted departure", departure)
    print("convergence criteria", converged)
    assert departure and converged
    print("evolution link evaluations", COST, "total", sum(COST.values()))


if __name__ == "__main__":
    main()
