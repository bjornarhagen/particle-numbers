"""Trace a spherical, nodeless family at g = 4.5. Run python run.py 16."""
import csv
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
G = 4.5
GRIDS = ((.125, 128), (.0625, 128), (.03125, 128), (.0625, 256))
START = .988
# Follow the same initial solution in both directions, with smaller steps
# toward the dilute limit. Keep .990 on both charge search paths.
LOW = tuple(i/1000 for i in range(986, 863, -2))
HIGH = (.990, .991, .992, .993, .994, .995, .996, .997, .998, .9987, .999, .99925)
FIELDS = ("h width kind omega q energy e_over_q dq_dw u0 v0 rms inside12 "
          "gradient virial edge_v residual")


def interior(h, width):
    """The endpoints 0 and width have zero transformed fields."""
    n = round(width/h)
    if h not in (.03125, .0625, .125, .25) or width < 96 or n*h != width:
        raise ValueError("Use a power of two from 1/32 to 1/4 and width >= 96 divisible by h")
    return h*np.arange(1, n)


def force(r, f, w):
    """Stationary equations for real u and rotating v, evaluated at interior nodes."""
    u, v = f
    h = r[0]
    z = r*(f - np.array([[1.], [0.]]))
    lap = np.diff(np.pad(z, ((0, 0), (1, 1))), n=2, axis=1)/(r*h*h)
    return lap + f*np.array([1-u*u-G*v*v, G*(1-u*u)-1-16*v*v+w*w])


def linear(r, f, w, rhs):
    """Solve minus the force Jacobian times df = rhs, in r*df coordinates."""
    u, v = f
    h2 = r[0]**2
    # Multiply by h². Off-diagonal blocks become minus the 2x2 identity.
    a = 2 + h2*(3*u*u+G*v*v-1)
    b = h2*(2*G*u*v)
    c = 2 + h2*(1-G*(1-u*u)+48*v*v-w*w)
    x, y = h2*r*rhs
    # Eliminate each node using the inverse block (A B / B C) at its left.
    blocks = []
    A = B = C = X = Y = 0.
    for i, j, k, p, q in zip(a.tolist(), b.tolist(), c.tolist(), x.tolist(), y.tolist()):
        i, j, k = i-A, j-B, k-C
        p, q = p+X, q+Y
        det = i*k-j*j
        A, B, C = k/det, -j/det, i/det
        X, Y = A*p+B*q, B*p+C*q
        blocks.append((A, B, C, X, Y))
    X = Y = 0.
    out = []
    for A, B, C, p, q in reversed(blocks):
        X, Y = p+A*X+B*Y, q+B*X+C*Y
        out.append((X, Y))
    return np.array(out[::-1]).T/r


def solve(r, w, f=None):
    """Newton iteration at fixed frequency. Follow a positive, monotone solution."""
    if f is None:
        v = .25*np.exp(-.5*(r/4)**2)
        f = np.array([np.sqrt(1-G*v*v), v])
    for _ in range(25):
        rhs = force(r, f, w)
        norm = abs(rhs).max()
        if norm < 2e-12:
            u, v = f
            if (0 < u.min() and u.max() <= 1+1e-11 and v.min() > 0 and
                    v[0] > .05 and np.diff(u).min() > -1e-11 and np.diff(v).max() < 1e-11):
                return f
            raise ArithmeticError(("lost nodeless branch", w, u.min(), v.min(), v.max()))
        delta = linear(r, f, w, rhs)
        for j in range(10):
            new = f + 2.**(-j)*delta
            if abs(force(r, new, w)).max() < norm:
                f = new
                break
        else:
            break
    raise ArithmeticError(("Newton iteration failed", w, norm))


def charge(r, f, w):
    return 4*np.pi*r[0]*w*np.sum((r*f[1])**2)


def slope(r, f, w):
    """Differentiate both equations wrt w and solve for du/dw, dv/dw."""
    rhs = np.zeros_like(f)
    rhs[1] = 2*w*f[1]
    _, dv = linear(r, f, w, rhs)
    return 4*np.pi*r[0]*np.sum(r*r*f[1]*(f[1]+2*w*dv))


def energy(r, f, w):
    u, v = f
    h = r[0]
    z = r*(f - np.array([[1.], [0.]]))
    gradient = (2*np.pi/h)*np.sum(np.diff(np.pad(z, ((0, 0), (1, 1))), axis=1)**2)
    potential = (1-u*u-G*v*v)**2/4 + v*v/2 + (16-G*G)*v**4/4
    total = gradient + 4*np.pi*h*np.sum(potential*r*r) + .5*w*charge(r, f, w)
    return total, gradient


def center(f):
    """Even extrapolation using the first two interior samples."""
    return (4*f[:, 0]-f[:, 1])/3


def row(r, f, w, kind):
    h = r[0]
    q = charge(r, f, w)
    e, t = energy(r, f, w)
    density = 4*np.pi*h*w*(r*f[1])**2
    rms = np.sqrt(np.sum(r*r*density)/q)
    inside = (density[r < 12].sum()+.5*density[r == 12].sum())/q
    return (h, r[-1]+h, kind, w, q, e, e/q, slope(r, f, w), *center(f),
            rms, inside, t, (e-w*q-2*t/3)/q, f[1, -1], abs(force(r, f, w)).max())


def root(r, left, right, test):
    """Interpolate the profiles to start each new solve inside a sign bracket."""
    a, fa = left
    b, fb = right
    x, y = test(r, fa, a), test(r, fb, b)
    if x*y > 0:
        raise ValueError(("root outside interval", a, b, x, y))
    for j in range(45):
        # Alternate a secant estimate with bisection if the bracket stalls.
        fraction = .5 if j % 4 == 3 or x == y else x/(x-y)
        w = a + fraction*(b-a)
        f = solve(r, w, fa + fraction*(fb-fa))
        z = test(r, f, w)
        if abs(z) < 1e-10 or abs(b-a) < 1e-12:
            return w, f
        if x*z > 0:
            a, fa, x = w, f, z
        else:
            b, fb, y = w, f, z
    raise ArithmeticError(("unresolved bracket", a, b))


def complete(r, f, w):
    """Return radial coordinates, u, v and frequency including both endpoints."""
    u, v = np.column_stack((center(f), f, [1., 0.]))
    return np.r_[0., r, r[-1]+r[0]], u, v, w


def at_frequency(omega, h=.125, width=128):
    """Follow the family to 0.864 <= omega <= 0.99925. Return r, u, v, omega."""
    if not LOW[-1] <= omega <= HIGH[-1]:
        raise ValueError("Frequency outside the scan")
    r = interior(h, width)
    f = solve(r, START)
    for w in LOW if omega < START else HIGH:
        if min(START, omega) < w < max(START, omega):
            f = solve(r, w, f)
    return complete(r, solve(r, omega, f), omega)


def at_charge(q, branch="compact", h=.125, width=128):
    """Return r, u, v, omega on the compact (Q=67–500) or diffuse (67–120) branch."""
    if branch not in ("compact", "diffuse") or not 67 <= q <= (500 if branch == "compact" else 120):
        raise ValueError("Use Q in [67,500] for compact or [67,120] for diffuse")
    r = interior(h, width)
    seed = solve(r, START)
    a = HIGH[0]
    fa = solve(r, a, seed)
    for b in (START, *LOW) if branch == "compact" else HIGH[1:]:
        fb = seed if b == START else solve(r, b, fa)
        if charge(r, fb, b) >= q:
            w, f = root(r, (a, fa), (b, fb), lambda r, f, w: charge(r, f, w)-q)
            return complete(r, f, w)
        a, fa = b, fb
    raise ArithmeticError(("failed to bracket charge", q))


def profiles(h, width):
    r = interior(h, width)
    start = solve(r, START)
    scan = {START: start}
    for path in (LOW, HIGH):
        f = start
        for w in path:
            f = solve(r, w, f)
            scan[w] = f
    for w, f in sorted(scan.items()):
        yield row(r, f, w, "scan")
    for tag, a, b, test in (
            ("fold", .988, .992, slope),
            ("binding", .974, .976, lambda r, f, w: energy(r, f, w)[0]-charge(r, f, w))):
        w, f = root(r, (a, scan[a]), (b, scan[b]), test)
        yield row(r, f, w, tag)
    if (h, width) == (.0625, 256):
        for q in (70, 80, 100, 110):
            for branch in ("compact", "diffuse"):
                _, u, v, w = at_charge(q, branch, h, width)
                yield row(r, np.array([u[1:-1], v[1:-1]]), w, branch)


if __name__ == "__main__":
    with (HERE/"profiles.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(FIELDS.split())
        for grid in GRIDS:
            for record in profiles(*grid):
                writer.writerow([x if isinstance(x, str) else f"{x:.14g}" for x in record])
            print("Solved spherical profiles on", grid, flush=True)
