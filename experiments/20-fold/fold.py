"""Predict slow departure just below the minimum charge of the radial family."""
import csv
from math import gamma as gamma_fn, pi, sqrt

import numpy as np

import modes
import profiles as p
import radial


GRIDS = ((.25, 192, .1, 0.), (.25, 192, .05, 0.), (.125, 192, .05, 0.),
         (.25, 320, .1, .6))
DELTAS = tuple(16.**(-i) for i in range(6))
KEY = "h width dt damping delta"
FIELDS = ("w q_fold center derivative curvature inertia scale rate prediction "
          "q_start w_compact w_diffuse gap_half growth "
          "half_time unit_time twice_time quarter_drop half_drop max_q_error sink_at_unit")


def integral(level):
    """Integral to a scaled drop y, with y=x² removing the singularity."""
    x, weights = np.polynomial.legendre.leggauss(40)
    z = .5*(x+1)*np.sqrt(level)
    return np.sqrt(level)*np.sum(weights/np.sqrt(1+z**4/3))


ASYMPTOTE = 3**.25*gamma_fn(.25)**2/(2*sqrt(pi))


def factor(w, dt):
    return np.sqrt(1-(w*dt/2)**2)


def polish(r, f, w):
    """Reduce the stationary residual before subtracting nearby charges."""
    for _ in range(2):
        f = f+p.linear(r, f, w, p.force(r, f, w))
    return f


def slope(r, f, w, dt):
    g = factor(w, dt)
    return p.slope(r, f, w)*g-p.charge(r, f, w)*w*dt**2/(4*g)


def minimum(h, width, dt):
    r = p.interior(h, width)
    seed = p.solve(r, p.START)
    end = p.solve(r, .992, p.solve(r, .990, seed))

    def derivative(r, f, w):
        return slope(r, polish(r, f, w), w, dt)

    w, f = p.root(r, (p.START, seed), (.992, end), derivative)
    f = polish(r, f, w)
    q = p.charge(r, f, w)*factor(w, dt)

    def curvature(eps):
        right = derivative(r, p.solve(r, w+eps, f), w+eps)
        left = derivative(r, p.solve(r, w-eps, f), w-eps)
        return (right-left)/(2*eps)

    coarse, fine = curvature(2e-6), curvature(1e-6)
    assert abs(coarse/fine-1) < 1e-6
    second = (4*fine-coarse)/3
    return r, f, w, q, second


def constants(r, f, w, dt, second):
    """Predict amplitude and time scales from local derivatives at the fold."""
    h = r[0]
    omega = w*factor(w, dt)
    cosine = 1-(w*dt)**2/2
    rhs = np.zeros_like(f)
    rhs[1] = 2*w*f[1]
    derivative = p.linear(r, f, w, rhs)
    vprime = p.center(derivative)[1]
    x, y = r*derivative
    phase = r*f[1]
    z = phase*((phase@y)/(phase@phase))
    # Invert the phase operator on the orthogonal complement of its zero mode.
    # Use sums from the tail, where subtracting two large sums would lose digits.
    tail = np.cumsum(((y-z)*phase)[::-1])[::-1]
    inverse = h*h*np.sum(tail[1:]**2/(phase[1:]*phase[:-1]))
    inertia = 4*pi*h*(x@x+cosine*(y@y)+4*omega**2*inverse+
                      omega**2*dt**2*(z@z)/cosine)
    scale = -vprime*sqrt(2/second)
    rate = (2*(w/omega)**2*second/inertia**2)**.25
    assert vprime < 0 and inertia > 0
    return vprime, inertia, scale, rate


def above(r, f, w, dt, q, delta):
    """Independent stationary comparison at Q* + delta."""
    def residual(r, f, w):
        return p.charge(r, f, w)*factor(w, dt)-q-delta

    pair = []
    # Shrink the bracket with the distance to the fold. A wide secant
    # bracket can stall on the nearly horizontal part of the branch.
    span = .004*sqrt(delta)
    for side in (w-span, w+span):
        outer = p.solve(r, side, f)
        if residual(r, outer, side) <= 0:
            side = w+1.5*(side-w)
            outer = p.solve(r, side, f)
        assert residual(r, outer, side) > 0
        t, a = p.root(r, (w, f), (side, outer), residual)
        a = polish(r, a, t)
        for _ in range(2):
            t -= residual(r, a, t)/slope(r, a, t, dt)
            a = polish(r, a, t)
        pair.append((t, a))
    (wc, compact), (wd, diffuse) = pair
    assert wc < w < wd
    assert max(abs(residual(r, a, t)) for t, a in pair) < 1e-11
    half_gap = (p.center(compact)[1]-p.center(diffuse)[1])/2
    count, growth = modes.growth(r, diffuse, wd, dt)
    assert count == 1
    return wc, wd, half_gap, growth


def launch(step, grid, stationary, delta, scale, rate):
    h, width, dt, damping = grid
    r, f, w, q, _ = stationary
    axis, u, v, _ = p.complete(r, f, w)
    omega = w*factor(w, dt)*(1-delta/q)
    cur, prev, _ = radial.start((axis, u, v, w, omega), dt, 0.)
    gamma = damping*(np.maximum(axis/width-.75, 0)*4)**2
    removed = np.zeros(1)
    jumps = round(1/dt)
    assert jumps*dt == 1
    s = scale*sqrt(delta)
    thresholds = np.array([s/2, s, 2*s, v[0]/4, v[0]/2])
    events = np.full(len(thresholds), np.nan)
    last = worst = sink_at_unit = 0.
    samples = []
    for t in range(round(12/(rate*delta**.25))+1):
        if t:
            cur, prev = radial.evolve(step, cur, prev, h, dt, jumps, gamma, removed)
        amplitude = np.linalg.norm((4*cur[1:, 1]-.5*cur[1:, 2])/(3*h))
        drop = v[0]-amplitude
        crossing = np.isnan(events) & (drop >= thresholds)
        if crossing.any():
            events[crossing] = t-1+(thresholds[crossing]-last)/(drop-last)
        done = np.isfinite(events).all()
        if t % 20 == 0 or crossing.any() or done:
            by_cell = 4*pi*h/dt*(prev[1]*cur[2]-prev[2]*cur[1])
            total = by_cell.sum()
            sink = removed[0]*4*pi*h
            if not t:
                q_start = total
            if crossing[1]:
                sink_at_unit = sink
            worst = max(worst, abs(total+sink-(q-delta)))
            samples.append((*grid, delta, t, v[0]-last, amplitude, total, sink))
        last = drop
        if done:
            return (q_start, *events, worst, sink_at_unit), samples
    raise ArithmeticError(("Missing crossings", grid, delta, events))


def main():
    step = radial.compile_radial()
    with (p.HERE/"times.csv").open("w", newline="") as a, \
         (p.HERE/"samples.csv").open("w", newline="") as b:
        timings, samples = [csv.writer(file, lineterminator="\n") for file in (a, b)]
        timings.writerow((KEY+" "+FIELDS).split())
        samples.writerow((KEY+" time previous amplitude q sink").split())
        for grid in GRIDS:
            h, width, dt, damping = grid
            stationary = minimum(h, width, dt)
            r, f, w, q, second = stationary
            vprime, inertia, scale, rate = constants(r, f, w, dt, second)
            for delta in DELTAS:
                prediction = integral(1)/(rate*delta**.25)
                test = above(r, f, w, dt, q, delta)
                result, rows = launch(step, grid, stationary, delta, scale, rate)
                full = (*grid, delta, w, q, p.center(f)[1], vprime, second, inertia, scale, rate,
                        prediction, result[0], *test, *result[1:])
                timings.writerow([f"{x:.15g}" for x in full])
                for row in rows:
                    samples.writerow([f"{x:.15g}" for x in row])
                a.flush()
                b.flush()
                print(f"{grid} δ={delta:.3g} predicted {prediction:.3f}, "
                      f"observed {result[2]:.3f}", flush=True)


if __name__ == "__main__":
    main()
