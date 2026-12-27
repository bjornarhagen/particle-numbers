"""Match the initial energy and momenta, changing only the phase map of v."""
from concurrent.futures import ThreadPoolExecutor
import os

import numpy as np

from cloud import BASE, HERE, HISTORY, Q, compile_solver, initial, noise, run, write


def basis(coord, p):
    x, y, z = np.meshgrid(coord, coord, coord, indexing="ij", sparse=True)
    linear = p[0]*x + p[1]*y + p[2]*z
    shear = p[3]*y*z + p[4]*z*x + p[5]*x*y
    return linear + shear + .5*p[6]*(x*x+y*y+z*z)


def moments(coord, amplitude, phase, derivative=False):
    """Discrete P, J and phase-dependent energy per Q and their Jacobian."""
    h = coord[1]-coord[0]
    grid = np.meshgrid(coord, coord, coord, indexing="ij", sparse=True)
    values, jac = np.zeros(7), np.zeros((7, 7))
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        a = np.moveaxis(amplitude, i, 0)
        weight = np.moveaxis(a[1:]*a[:-1], 0, i)*h*h/Q
        delta = np.diff(phase, axis=i)
        sine = weight*np.sin(delta)
        cosine = weight*np.cos(delta)
        values[i] = sine.sum()
        values[3+j] += (sine*grid[k]).sum()
        values[3+k] -= (sine*grid[j]).sum()
        values[6] += (weight.sum()-cosine.sum())/h
        if derivative:
            # Phase differences of each basis polynomial divided by h.
            mid = np.moveaxis(((coord[:-1]+coord[1:])/2)[:, None, None], 0, i)
            for col, slope in ((i, 1), (3+j, grid[k]), (3+k, grid[j]), (6, mid)):
                grad = h*cosine*slope
                jac[i, col] += grad.sum()
                jac[3+j, col] += (grad*grid[k]).sum()
                jac[3+k, col] -= (grad*grid[j]).sum()
                jac[6, col] += (sine*slope).sum()
    return values, jac


def match(coord, amplitude, target, base, sign):
    # Two Newton starts select opposite signs of the radial phase curvature.
    p = np.array([*target[:3], 0, 0, .013, sign*.019])
    for _ in range(12):
        theta = base + basis(coord, p)
        actual, jac = moments(coord, amplitude, theta, True)
        error = np.max(abs(actual-target))
        if error < 1e-11 and sign*p[-1] > 0:
            return theta, p, error
        p += np.linalg.solve(jac, target-actual)
    raise ArithmeticError("Failed to match the offset cloud")


def canonical(f, coord):
    """Independent check by centered field derivatives with reflecting ends."""
    h = coord[1]-coord[0]
    grid = np.meshgrid(coord, coord, coord, indexing="ij", sparse=True)
    linear, angular = np.zeros(3), np.zeros(3)
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        density = np.zeros_like(f[2])
        for field, speed in ((f[2], -f[3]), (f[3], f[2])):
            d = np.diff(field, axis=i)
            view = np.moveaxis(density, i, 0)
            v = np.moveaxis(speed, i, 0)
            diff = np.moveaxis(d, i, 0)
            view[1:] += v[1:]*diff
            view[:-1] += v[:-1]*diff
        linear[i] = density.sum()
        angular[j] += (density*grid[k]).sum()
        angular[k] -= (density*grid[j]).sum()
    return np.r_[linear, angular]*(.5*h*h/Q)


def compare(step, settings):
    h, width, seed = settings
    coord = (np.arange(round(2*width/h))+.5)*h-width
    source, _ = initial(coord, "offset", seed)
    amplitude = np.hypot(*source[2:])
    x, y = coord[:, None, None], coord[None, :, None]
    _, phase_noise, _ = noise(coord, seed)
    base = .35*phase_noise
    offset = base + np.tanh(x/2.4)*(1.5+2.4*np.tanh(y/16))
    target = moments(coord, amplitude, offset)[0]
    batch = []
    for kind, sign in (("offset", 0), ("positive", 1), ("negative", -1)):
        f = source.copy()
        if sign:
            theta, p, error = match(coord, amplitude, target, base, sign)
            f[2], f[3] = amplitude*np.cos(theta), amplitude*np.sin(theta)
        else:
            theta, p, error = offset, [None]*7, 0.
        jump = max(abs(np.diff(theta, axis=i)).max() for i in range(3))
        assert jump < np.pi/2
        np.testing.assert_allclose(np.hypot(*f[2:]), amplitude, atol=1e-14, rtol=0)
        conserved = canonical(f, coord)
        np.testing.assert_allclose(conserved, target[:6], atol=2e-11, rtol=0)
        start, rows = run(step, (h, width, kind, 4.5, seed), (f, jump), end=80)
        if sign:
            assert abs(start[-1]-batch[0][0][8]) < 2e-11
        batch.append(((*start, *conserved, error, *p), rows))
    return batch


def main():
    step = compile_solver()
    cases = [(*BASE, seed) for seed in range(1, 9)] + [(.5, 30, 1), (.75, 39, 1)]
    with (HERE/"matched.csv").open("w", newline="") as starts, (HERE/"history.csv").open("w", newline="") as history:
        start_row = write(starts, "dt max_jump jz_over_q e_over_q px py pz jx jy jz error "
                          "x y z yz zx xy radial")
        data_row = write(history, HISTORY)
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "3"))) as pool:
            for batch in pool.map(lambda case: compare(step, case), cases):
                for start, rows in batch:
                    start_row(start)
                    for row in rows:
                        data_row(row)
                starts.flush()
                history.flush()


if __name__ == "__main__":
    main()
