"""Track radial vibrations of the compact branch up to the first vacuum threshold."""
import csv
from math import asin, sin, sqrt, pi
import numpy as np
import profiles as p
import fold


def operators(r, f, w, dt, exterior=True):
    # Three transformed fields. Off-site blocks are minus the identity.
    u, v = f
    h2 = r[0]**2
    a = 2+h2*(3*u*u+p.G*v*v-1)
    b = h2*(2*p.G*u*v)
    d = 2+h2*(1-p.G*(1-u*u)+16*v*v-w*w)
    c = d+h2*32*v*v
    cosine = 1-(w*dt)**2/2
    omega = w*sqrt(1-(w*dt/2)**2)
    gap = 2*(asin(dt/2)-asin(w*dt/2))/dt

    def matrix(rate):
        l = h2*(2*sin(rate*dt/2)/dt)**2
        k = -2*h2*omega*sin(rate*dt)/dt
        x, y, z = a-l, c-cosine*l, d-cosine*l
        cross = np.full_like(d, k)
        if exterior:
            # Match the two sidebands and the real field to the vacuum recurrence.
            def tail(mass2):
                t = .5*h2*max(0., mass2)
                return 1/(1+t+sqrt(t*(2+t)))

            plus = tail(1-w*w-cosine*l/h2+k/h2)
            minus = tail(1-w*w-cosine*l/h2-k/h2)
            x[-1] -= tail(2-l/h2)
            y[-1] -= .5*(plus+minus)
            z[-1] -= .5*(plus+minus)
            cross[-1] -= .5*(plus-minus)
        return x, b, y, z, cross

    return matrix, gap


def negatives(a, b, c, d, k):
    # Successive symmetric three-by-three pivots. The positive roots of
    # det(z I + block) count its negative eigenvalues.
    A = B = C = D = E = F = 0.
    count = 0
    for i, j, l, m, t0 in zip(a.tolist(), b.tolist(), c.tolist(), d.tolist(), k.tolist()):
        p, q, r = i-A, j-B, -C
        s, t, u = l-D, t0-E, m-F
        A, B, C = s*u-t*t, r*t-q*u, q*t-r*s
        D, E, F = p*u-r*r, q*r-p*t, p*s-q*q
        det = p*A+q*B+r*C
        if det == 0:
            raise ArithmeticError("Singular radial pivot")
        sign = False
        for coefficient in (p+s+u, A+D+F, det):
            if coefficient:
                count += (coefficient < 0) != sign
                sign = coefficient < 0
        A, B, C, D, E, F = A/det, B/det, C/det, D/det, E/det, F/det
    return count


BASE = (.25, 128, .1)
GRIDS = (BASE, (.25, 256, .1), (.25, 128, .05), (.125, 128, .05),
         (.0625, 128, .025), (.0625, 256, .025), (.03125, 128, .0125))
FREQUENCIES = (.989, .988, .986, .984, .982, .980, .978, .977, .9765,
               .976, .975, .974, .972, .970, .96, .94)
KEY = "h width dt"
MODE = "w q gap count frequency length"
EDGE = "exterior n w_fold q_fold gap_fold rate w q gap excess predicted"


def frequency(r, f, w, dt):
    matrix, gap = operators(r, f, w, dt)
    lo, hi = .005*gap, gap
    count = negatives(*matrix(lo))
    assert count == 1
    bins = [negatives(*matrix(gap*j/16)) for j in range(1, 17)]
    assert bins == sorted(bins) and set(bins) <= {1, 2}
    if bins[-1] == count:
        return gap, count, None, None
    for _ in range(32):
        mid = .5*(lo+hi)
        if negatives(*matrix(mid)) == count:
            lo = mid
        else:
            hi = mid
    rate = .5*(lo+hi)
    sideband = 2*sin(asin(w*dt/2)+rate*dt/2)/dt
    length = r[0]/(2*np.arcsinh(.5*r[0]*sqrt(1-sideband**2)))
    return gap, bins[-1], rate, length


def edge(grid, state, n, exterior):
    h, width, dt = grid
    r, f, w, q, curvature = state
    rate = fold.constants(r, f, w, dt, curvature)[3]
    gap = operators(r, f, w, dt)[1]
    # n times the lowest breathing frequency reaches the gap.
    predicted = (gap/(rate*n))**4
    lo, hi = .974, w
    a = p.solve(r, lo, p.solve(r, .982, p.solve(r, p.START)))
    b = f

    def count(t, shape):
        mat, limit = operators(r, shape, t, dt, exterior)
        return negatives(*mat(limit/n))

    assert count(lo, a) == 1 and count(hi, b) == 2
    for _ in range(27):
        t = .5*(lo+hi)
        shape = p.solve(r, t, .5*(a+b))
        if count(t, shape) == 1:
            lo, a = t, shape
        else:
            hi, b = t, shape
    t = .5*(lo+hi)
    profile = p.solve(r, t, .5*(a+b))
    limit = operators(r, profile, t, dt)[1]
    target = p.charge(r, profile, t)*fold.factor(t, dt)
    return (*grid, int(exterior), n, w, q, gap, rate, t, target, limit, target-q, predicted)


def main():
    with (p.HERE/"modes.csv").open("w", newline="") as a, \
         (p.HERE/"edges.csv").open("w", newline="") as b:
        modes, edges = [csv.writer(x, lineterminator="\n") for x in (a, b)]
        modes.writerow((KEY+" "+MODE).split())
        edges.writerow((KEY+" "+EDGE).split())
        for grid in GRIDS:
            print(grid, flush=True)
            h, width, dt = grid
            state = fold.minimum(h, width, dt)
            r, f, w = state[:3]
            for t in FREQUENCIES:
                while w > t+.0021:
                    w -= .002
                    f = p.solve(r, w, f)
                f, w = p.solve(r, t, f), t
                q = p.charge(r, f, w)*fold.factor(w, dt)
                modes.writerow((*grid, w, q, *frequency(r, f, w, dt)))
            for n in (1, 2, 3, 4, 5, 8, 12, 16):
                edges.writerow(edge(grid, state, n, True))
            edges.writerow(edge(grid, state, 1, False))
            a.flush()
            b.flush()


if __name__ == "__main__":
    main()
