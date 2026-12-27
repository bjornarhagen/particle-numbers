"""Compute the two rates directly from the stationary three-dimensional cloud."""
import csv
import numpy as np
from math import asin, asinh, sqrt, pi
from cube import Cube, GRIDS, HERE, linear, G


def secular(cube, state, w, x):
    """Retain the uniform phase projection exactly and invert on its complement."""
    u, v = state
    d = cube.dt
    c = 1-(w*d)**2/2
    omega = w*sqrt(1-(w*d/2)**2)
    norm = cube.dot(v, v)

    def parallel(y):
        return v*(cube.dot(v, y)/norm)

    mass = 1-w*w
    potential = G*(u*u-1)+16*v*v
    m = mass+c*x
    coupling = 2*omega*sqrt(abs(x)*(1+d*d*x/4))
    sign = 1 if x >= 0 else -1
    a, b = 3*(u*u-1)+G*v*v, 2*G*u*v
    inverse = cube.vacuum(np.array([cube.laplace+2+x, cube.laplace+m, cube.laplace+m]))

    def correction(z):
        X, Y, Z = z
        return np.array([a*X+b*Y, b*X+(potential+32*v*v)*Y+sign*coupling*Z,
                         potential*Z+mass*parallel(Z)-coupling*(Y-parallel(Y))])

    def apply(z):
        return z+inverse(correction(z))

    rhs = np.zeros((3, *v.shape))
    rhs[1] = v
    z = linear(apply, inverse(rhs))
    errors = -cube.lap(z)+np.array([2+x, m, m])[:, None, None, None]*z+correction(z)-rhs
    g = 1+4*omega**2*(1+d*d*x/4)/c*cube.dot(v, z[1])/norm
    Z = -sign*z[2]-coupling/(c*abs(x))*parallel(z[1]) if x else None
    return g, np.max(abs(errors)), (z[0], z[1], Z)


def rate(cube, state, w, initial):
    x, last = initial, 0.
    prev = secular(cube, state, w, last)[0]
    for i in range(10):
        g, residual, mode = secular(cube, state, w, x)
        if abs(g) < 1e-10:
            break
        x, last, prev = x-g*(x-last)/(g-prev), x, g
    assert abs(g) < 1e-10 and initial*x > 0
    f = asinh if x > 0 else asin
    measured = 2*f(cube.dt*sqrt(abs(x))/2)/cube.dt
    step_error = test_step(cube, state, w, mode, x)
    return measured, x, g, residual, step_error, i+1


def test_step(cube, state, w, mode, x):
    """Check independent quadratures on the original linearized time stencil."""
    u, v = state
    X, Y, Z = mode
    d = cube.dt
    theta = 2*asin(w*d/2)
    direction = 1 if x > 0 else -1
    even = 1+d*d*x/2
    odd = d*sqrt(abs(x)*(1+d*d*x/4))
    error = 0.
    for a, b in ((1, 0), (0, 1)):
        def layer(j):
            A = a if not j else even*a+direction*j*odd*b
            B = b if not j else even*b+j*odd*a
            value = (A*Y+1j*B*Z)*np.exp(1j*j*theta)
            return np.array([A*X, value.real, value.imag])

        now = layer(0)
        du, dv, dz = now
        accel = (layer(1)-2*now+layer(-1))/d**2
        forces = cube.lap(now)
        forces[0] += (1-3*u*u-G*v*v)*du-2*G*u*v*dv
        forces[1] += (G*(1-u*u)-1-48*v*v)*dv-2*G*u*v*du
        forces[2] += (G*(1-u*u)-1-16*v*v)*dz
        error = max(error, abs(accel-forces).max())
    return error


def refine(cube, w, initial):
    f = cube.solve(w, initial)
    return f+cube.solve_linear(f, w, cube.force(f, w))


def match(cube, minimum, delta, sign):
    w0, base, derivative, curvature = minimum
    target = cube.charge(base, w0)+delta
    step = sign*sqrt(2*delta/curvature)
    w = w0+step
    f = refine(cube, w, base+step*derivative)
    for _ in range(8):
        error = cube.charge(f, w)-target
        if abs(error) < 1e-12:
            return w, f, error
        df = cube.tangent(f, w)
        scale = sqrt(1-(w*cube.dt/2)**2)
        slope = (2*w*scale*cube.dot(f[1], df[1])
                 +(1-(w*cube.dt)**2/2)/scale*cube.dot(f[1], f[1]))
        step = -error/slope
        w += step
        f = refine(cube, w, f+step*df)
    raise ArithmeticError(("charge mismatch", error))


def main():
    fields = "h width dt delta"
    extra = ("direction w mismatch residual rate eigenvalue secular linear_error "
             "step_error iterations")
    with (HERE/"modes.csv").open("w", newline="") as m, (HERE/"pairs.csv").open("w", newline="") as f:
        modes, pairs = [csv.writer(file, lineterminator="\n") for file in (m, f)]
        modes.writerow((fields+" "+extra).split())
        pairs.writerow((fields+" predicted frequency growth ratio correction").split())
        for grid in GRIDS:
            cube = Cube(grid)
            minimum = cube.minimum()
            w, base, df, curvature = minimum
            coefficient = cube.coefficients(minimum)[3]
            minimum = w, refine(cube, w, base), df, curvature
            for j in (range(4, 13) if grid == GRIDS[0] else (6, 8, 10, 12)):
                delta = 4.**-j
                predicted = coefficient*delta**.25
                rates = []
                for sign in (-1, 1):
                    w, state, error = match(cube, minimum, delta, sign)
                    series = rate(cube, state, w, sign*predicted**2)
                    residual = abs(cube.force(state, w)).max()
                    modes.writerow((*grid, delta, sign, w, error, residual, *series))
                    rates.append(series[0])
                ratio = rates[1]/rates[0]
                pairs.writerow((*grid, delta, predicted, *rates, 2*pi*ratio, (1-ratio)/sqrt(delta)))
                print(grid, j, 2*pi*ratio, flush=True)
                m.flush()
                f.flush()


if __name__ == "__main__":
    main()
