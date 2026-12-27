"""Compare radial phase efficiency with changes in shell radii. Run python run.py 35."""
import csv
from math import sqrt
from pathlib import Path

import numpy as np

import profiles as p


HERE = Path(__file__).resolve().parent
BASE = (4.5, .0625, 256)
GRIDS = (BASE, (4.5, .25, 256), (4.5, .125, 256), (4.5, .0625, 128),
         (4.5, .0625, 384), (4.45, .0625, 256), (4.55, .0625, 256))
FIELDS = ("g h width kind omega q dq_dw rms mean_standard drms_dw dmean_dw "
          "cost_optimal cost_quadratic cost_standard amplitude_cos "
          "quadratic standard efficiency shell_cos shell_error residual")
SHELLS = "width omega dw fraction weight r_minus r r_plus twice_gradient"
# y = 1 - (1-t)^2 gives more resolution to the fast moving outer shells.
NODES, WEIGHTS = np.polynomial.legendre.leggauss(128)
T = (1+NODES)/2
FRACTION, WEIGHTS = T*(2-T), WEIGHTS*(1-T)


def tangent(r, f, w):
    """Use transformed fields. b is the shape derivative times the original norm."""
    phi = r*f[1]
    rhs = np.zeros_like(f)
    rhs[1] = 2*w*f[1]
    dv = r*p.linear(r, f, w, rhs)[1]
    dq = 4*np.pi*r[0]*(phi@(phi+2*w*dv))
    return phi, dv-phi*((phi@dv)/(phi@phi)), dq


def family(r, full):
    seed = p.solve(r, p.START)
    scan = {p.START: seed}
    for path in (p.LOW, p.HIGH):
        f = seed
        for w in path:
            if not full and (w < .924 or p.G != 4.5 and w > .993):
                break
            f = p.solve(r, w, f)
            scan[w] = f
    for w, f in sorted(scan.items()):
        if full or w == .99925:
            yield "scan", w, f

    def root(a, b, test):
        return p.root(r, (a, scan[a]), (b, scan[b]), test)

    yield "fold", *root(.988, .993, p.slope)
    shapes = (("rms", r*r), ("standard", r*r/(100+r*r)))
    for label, shape in shapes:
        def slope(r, f, w):
            phi, b, _ = tangent(r, f, w)
            return 2*(b@(shape*phi))/(phi@phi)
        yield label+"_min", *root(.924, .956, slope)

    if full:
        # Predict the two zeros using stationary shapes alone. Interpolate a
        # parabola through each sampled minimum and its two closest neighbors.
        ws = sorted(scan)
        for label, shape in shapes:
            means = [np.average(shape, weights=(r*scan[w][1])**2) for w in ws]
            if label == "rms":
                means = np.sqrt(means)
            i = np.argmin(means)
            a, b, c = means[i-1:i+2]
            w = ws[i]+(ws[i+1]-ws[i-1])*(a-c)/(4*(a+c-2*b))
            yield label+"_prediction", w, p.solve(r, w, scan[ws[i]])

        for q in (100, 134, 135, 136, 137, 138):
            def excess(r, f, w):
                return p.charge(r, f, w)-q
            a, b = (.950, .962) if q == 100 else (.934, .942)
            yield "compact", *root(a, b, excess)
            if q == 100:
                yield "diffuse", *root(.998, .999, excess)


def quantiles(r, f):
    """Invert the normalized cumulative charge at cell faces by local cubic fits."""
    enclosed = np.cumsum((r*f[1])**2)
    y = enclosed/enclosed[-1]
    i = np.clip(np.searchsorted(y, FRACTION)-2, 0, len(y)-4)
    x = np.zeros_like(FRACTION)
    for j in range(4):
        term = r[i+j]+r[0]/2
        for k in range(4):
            if j != k:
                term *= (FRACTION-y[i+k])/(y[i+j]-y[i+k])
        x += term
    if x[0] <= 0 or x[-1] >= r[-1] or np.diff(x).min() <= 0:
        raise ArithmeticError("Unresolved shell radii")
    return x


def shell_fit(r, f, w, gradient):
    """Estimate dx/dw at fixed charge fraction from two nearby stationary solves."""
    dw = .002*(1-w)
    left = quantiles(r, p.solve(r, w-dw, f))
    x = quantiles(r, f)
    right = quantiles(r, p.solve(r, w+dw, f))
    shift = (right-left)/(2*dw)
    predicted = np.interp(x, r[:-1]+r[0]/2, 2*gradient)
    power = WEIGHTS@(shift**2)
    cosine = (WEIGHTS@(x*shift))/sqrt((WEIGHTS@(x*x))*power)
    error = sqrt((WEIGHTS@((shift-predicted)**2))/power)
    rows = [(r[-1]+r[0], w, dw, *s) for s in zip(FRACTION, WEIGHTS, left, x, right, predicted)]
    return cosine, error, rows


def measure(r, f, w):
    h = r[0]
    phi, b, dq = tangent(r, f, w)
    norm = phi@phi
    quad = r*r
    standard = quad/(100+quad)
    rms = sqrt((phi@(quad*phi))/norm)
    drms = (b@(quad*phi))/(norm*rms)
    mean = (phi@(standard*phi))/norm
    dmean = 2*(b@(standard*phi))/norm

    # The centered commutator [L, r²] phi / 4 gives a discrete dilation.
    z = np.pad(phi, 1)
    dilation = -r*(z[2:]-z[:-2])/(2*h)-(z[2:]+z[:-2])/4
    amplitude_cos = (dilation@b)/sqrt((dilation@dilation)*(b@b))

    # Integrate from the outer boundary as in 32. Constant phases drop out.
    bonds = phi[1:]*phi[:-1]
    tail = np.cumsum((b*phi)[::-1])[::-1][1:]
    optimal = h*tail/bonds
    gradients = (optimal, np.diff(quad)/h, np.diff(standard)/h)
    costs = [(bonds@(a*a))/norm for a in gradients]
    quadratic, original = [(bonds@(optimal*a))/(norm*sqrt(costs[0]*c))
                           for a, c in zip(gradients[1:], costs[1:])]
    fit, error, shells = shell_fit(r, f, w, optimal)
    row = (w, p.charge(r, f, w), dq, rms, mean, drms, dmean, *costs, amplitude_cos,
           quadratic, original, quadratic**2, fit, error, abs(p.force(r, f, w)).max())
    return row, shells


def save(name, fields, rows):
    with (HERE/name).open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    rows, profiles = [], []
    old = p.G
    try:
        for grid in GRIDS:
            p.G, h, width = grid
            r = p.interior(h, width)
            for kind, w, f in family(r, grid == BASE):
                row, shells = measure(r, f, w)
                rows.append((*grid, kind, *row))
                if (grid == BASE and (kind in ("rms_min", "fold") or w == .900)
                        or w == .99925 and h == .0625):
                    profiles.extend(shells)
    finally:
        p.G = old
    save("efficiency.csv", FIELDS, rows)
    save("profiles.csv", SHELLS, profiles)


if __name__ == "__main__":
    main()
