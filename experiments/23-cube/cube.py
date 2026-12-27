"""Steady rotating states on the actual Cartesian release grid, in an even octant."""
import csv
from math import pi, sqrt
from pathlib import Path

import numpy as np

import profiles


HERE = Path(__file__).resolve().parent
G = 4.5
BASE = (1., 40, .4)
GRIDS = (BASE, (1., 40, .2), (1., 56, .4), (.75, 40.5, .3))
DELTAS = (.25, .0625, .015625)


def linear(apply, source):
    """GMRES with an exact vacuum inverse built into the supplied operator."""
    norm = np.linalg.norm(source.ravel())
    if not norm:
        return np.zeros_like(source)
    n = 64
    q = np.empty((n+1, source.size))
    q[0] = source.ravel()/norm
    h = np.zeros((n+1, n))
    rhs = np.zeros(n+1)
    rhs[0] = norm
    for j in range(n):
        v = apply(q[j].reshape(source.shape)).ravel()
        # Twice through the basis to preserve orthogonality near convergence.
        for _ in range(2):
            weights = q[:j+1]@v
            h[:j+1, j] += weights
            v -= weights@q[:j+1]
        h[j+1, j] = np.linalg.norm(v)
        a = h[:j+2, :j+1]
        y = np.linalg.lstsq(a, rhs[:j+2], rcond=None)[0]
        if np.linalg.norm(a@y-rhs[:j+2]) <= norm*2e-12:
            return (y@q[:j+1]).reshape(source.shape)
        q[j+1] = v/h[j+1, j]
    raise ArithmeticError("Krylov solve failed to reach tolerance")


class Cube:
    """Sites 0,...,N−1 with reflection through 0 and vacuum at N."""
    def __init__(self, grid):
        h, width, dt = grid
        n = round(width/h)
        assert n*h == width
        self.grid = grid
        self.n, self.h, self.dt = n, h, dt
        j = np.arange(n)
        k = (j+.5)*pi/n
        self.basis = np.cos(np.outer(j, k))
        d = np.full(n, 2.)
        d[0] = 1.
        self.forward = (self.basis.T*d)/n
        self.weights = (h**3*d[:, None, None]*d[None, :, None]*d[None, None, :])
        self.laplace = self.sum3(4*np.sin(k/2)**2/h**2)
        self.r2 = self.sum3((h*j)**2)

    @staticmethod
    def sum3(a):
        return a[:, None, None]+a[None, :, None]+a[None, None, :]

    def dot(self, a, b):
        return np.sum(self.weights*a*b)

    def lap(self, a):
        pad = np.pad(a, [(0, 0)]*(a.ndim-3)+[(1, 1)]*3, mode="reflect")
        pad[..., -1, :, :] = pad[..., :, -1, :] = pad[..., :, :, -1] = 0
        s = (pad[..., 2:, 1:-1, 1:-1]+pad[..., :-2, 1:-1, 1:-1]
             +pad[..., 1:-1, 2:, 1:-1]+pad[..., 1:-1, :-2, 1:-1]
             +pad[..., 1:-1, 1:-1, 2:]+pad[..., 1:-1, 1:-1, :-2])
        return (s-6*a)/self.h**2

    def vacuum(self, spectrum):
        """Inverse of minus the discrete Laplacian plus constant mass terms."""
        def transform(a, m):
            for _ in range(3):
                a = np.moveaxis(a@m.T, -1, -3)
            return a

        def inverse(a):
            return transform(transform(a, self.forward)/spectrum, self.basis)
        return inverse

    def force(self, f, w):
        u, v = f
        return self.lap(np.array([u-1, v])) + f*np.array(
            [1-u*u-G*v*v, G*(1-u*u)-1-16*v*v+w*w])

    def solve_linear(self, f, w, rhs):
        u, v = f
        a = 3*(u*u-1)+G*v*v
        b = 2*G*u*v
        c = G*(u*u-1)+48*v*v
        inverse = self.vacuum(np.array([self.laplace+2, self.laplace+(1-w*w)]))

        def apply(z):
            x, y = z
            return z+inverse(np.array([a*x+b*y, b*x+c*y]))

        return linear(apply, inverse(rhs))

    def solve(self, w, initial=None):
        if initial is None:
            r, u, v, _ = profiles.at_frequency(w)
            initial = np.array([np.interp(np.sqrt(self.r2), r, x) for x in (u, v)])
        f = initial
        for _ in range(12):
            rhs = self.force(f, w)
            err = abs(rhs).max()
            if err < 1e-13:
                assert f[1, 0, 0, 0] > .05 and f.min() > 0
                return f
            df = self.solve_linear(f, w, rhs)
            for k in range(7):
                candidate = f+2.**(-k)*df
                if abs(self.force(candidate, w)).max() < err:
                    f = candidate
                    break
            else:
                break
        raise ArithmeticError(("stationary solve failed", w, err))

    def charge(self, f, w):
        return w*sqrt(1-(w*self.dt/2)**2)*self.dot(f[1], f[1])

    def tangent(self, f, w):
        rhs = np.zeros_like(f)
        rhs[1] = 2*w*f[1]
        return self.solve_linear(f, w, rhs)

    def derivatives(self, f, w, df):
        """Two implicit profile derivatives and the discrete charge derivatives."""
        u, v = f
        x, b = df
        rhs = np.array([-6*u*x*x-4*G*v*x*b-2*G*u*b*b,
                        2*v+4*w*b-2*G*v*x*x-4*G*u*x*b-96*v*b*b])
        ddv = self.solve_linear(f, w, rhs)[1]
        d = self.dt
        s, c = sqrt(1-(w*d/2)**2), 1-(w*d)**2/2
        omega, first, second = w*s, c/s, -w*d*d/s+c*w*d*d/(4*s**3)
        i = self.dot(v, v)
        di = 2*self.dot(v, b)
        ddi = 2*(self.dot(v, ddv)+self.dot(b, b))
        return first*i+omega*di, second*i+2*first*di+omega*ddi

    def minimum(self):
        w = .99015
        f = self.solve(w)
        for _ in range(8):
            df = self.tangent(f, w)
            slope, curvature = self.derivatives(f, w, df)
            assert curvature > 0
            if abs(slope) < 1e-7:
                return w, f, df, curvature
            dw = -slope/curvature
            w += dw
            f = self.solve(w, f+dw*df)
        raise ArithmeticError("failed to locate the fold")

    def at_offset(self, minimum, delta, branch=-1):
        w, f, df, curvature = minimum
        target = self.charge(f, w)+delta
        dw = branch*sqrt(2*delta/curvature)
        for _ in range(10):
            w += dw
            f = self.solve(w, f+dw*df)
            error = self.charge(f, w)-target
            if abs(error) < 2e-10:
                assert (w-minimum[0])*branch > 0
                return w, f
            df = self.tangent(f, w)
            s = sqrt(1-(w*self.dt/2)**2)
            slope = 2*w*s*self.dot(f[1], df[1])+(1-(w*self.dt)**2/2)/s*self.dot(f[1], f[1])
            dw = -error/slope
        raise ArithmeticError("failed to match launch charge")


    def phase_inverse(self, minimum):
        """Tangent split into phase directions and the projected inverse of L."""
        w, f, df, curvature = minimum
        u, v = f
        x, b = df
        norm = self.dot(v, v)

        def parallel(y):
            return v*(self.dot(v, y)/norm)

        b0 = parallel(b)
        perp = b-b0
        potential = G*(u*u-1)+16*v*v
        inverse = self.vacuum(self.laplace+(1-w*w))

        def apply(y):
            return y+inverse(potential*y+(1-w*w)*parallel(y))

        # Lift the exact phase zero mode by the vacuum mass squared.
        solution = linear(apply, inverse(perp))
        solution -= parallel(solution)
        err = -self.lap(solution)+(potential+1-w*w)*solution-perp
        assert abs(err).max() < 1e-8
        return b0, perp, solution

    def coefficients(self, minimum):
        """Slow mode and the critical phase estimate, as in 20 and 22."""
        w, f, df, curvature = minimum
        x, b = df
        v, dt = f[1], self.dt
        omega = w*sqrt(1-(w*dt/2)**2)
        c = 1-(w*dt)**2/2
        b0, perp, solution = self.phase_inverse(minimum)
        mu = (self.dot(x, x)+c*self.dot(b, b)+4*omega**2*self.dot(perp, solution)
              +(omega*dt)**2/c*self.dot(b0, b0))
        projection = -2*omega*self.dot(perp, v*self.r2/(100+self.r2))/mu
        scale = -b[0, 0, 0]*sqrt(2/curvature)
        rate = (2*curvature*(w/omega)**2/mu**2)**.25
        critical = sqrt(8/(3*curvature))*rate/abs(projection)
        assert projection < 0 and mu > 0 and scale > 0
        return mu, projection, scale, rate, critical


def controls():
    rng = np.random.default_rng(23)
    small = Cube((.75, 6, .25))
    # Check against the full domain, including a point on each reflection plane.
    a = rng.normal(size=small.r2.shape)
    n = small.n
    idx = abs(np.arange(1-n, n))
    all_sites = a[np.ix_(idx, idx, idx)]
    pad = np.pad(all_sites, 1)
    direct = sum(np.diff(pad, 2, axis=k)[tuple(slice(None) if j == k else slice(1, -1)
                                              for j in range(3))] for k in range(3))
    np.testing.assert_allclose(direct/small.h**2, small.lap(a)[np.ix_(idx, idx, idx)])
    np.testing.assert_allclose(small.dot(a, a), np.sum(all_sites**2)*small.h**3)
    np.testing.assert_allclose(small.vacuum(small.laplace+.02)(-small.lap(a)+.02*a),
                               a, atol=1e-11)


def main():
    controls()
    fields = ("h width dt branch delta w q u0 v0 residual anisotropy slope curvature "
              "inertia projection scale rate critical")
    with (HERE/"profiles.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(fields.split())
        for grid in GRIDS+((1., 40, .05), (.75, 40.5, .05), (.5, 40, .05), (.5, 56, .05)):
            cube = Cube(grid)
            minimum = cube.minimum()
            w, f, df, curvature = minimum
            slope, _ = cube.derivatives(f, w, df)
            constants = cube.coefficients(minimum)

            def row(name, delta, t, state):
                u, v = state
                j = round(2/grid[0])
                # Two equal radii along inequivalent cubic directions.
                difference = v[3*j, 4*j, 0]/v[5*j, 0, 0]-1
                data = (*grid, name, delta, t, cube.charge(state, t), u[0, 0, 0], v[0, 0, 0],
                        abs(cube.force(state, t)).max(), difference)
                if name == "fold":
                    data += (slope, curvature, *constants)
                else:
                    data += (None,)*7
                writer.writerow(x if isinstance(x, str) or x is None else f"{x:.15g}" for x in data)

            row("fold", 0, w, f)
            print(grid, "fold", cube.charge(f, w), "critical coefficient", constants[-1], flush=True)
            if grid in GRIDS:
                for delta in DELTAS:
                    for sign, branch in ((-1, "compact"), (1, "diffuse")):
                        row(branch, delta, *cube.at_offset(minimum, delta, sign))
            file.flush()


if __name__ == "__main__":
    main()
