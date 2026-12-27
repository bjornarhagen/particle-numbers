"""A continuous family of approximate waves with explicit error bounds."""

import csv
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from math import ceil, floor, prod, sqrt
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent


def load(name, path):
    old = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec = spec_from_file_location(name, path)
        module = module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    finally:
        sys.dont_write_bytecode = old


old = ROOT/"source569.py"
c = load("residual", old if old.exists() else ROOT.parent/"569-certificate"/"certificate.py")
N, DX, UP = c.N, c.DX, c.UP
CHARGE = sqrt(5)*c.J*(11/96)**2
NODES = tuple(Q(i, 5) for i in range(-5, 6, 2))
SITES = list(range(-32, 33, 8))
BASE = 919
START = "q_tick x_tick Aplus Bplus Aminus Bminus"
END = "rho j low high radius readout time amplitude"


def basis(a):
    p = [Q(1)]
    for b in NODES:
        if a != b:
            p = [(x-b*y)/(a-b) for x, y in zip([0]+p, p+[0], strict=True)]
    return p


C = np.array([basis(x) for x in NODES], dtype=float).T


def launch(sign, node):
    # As in 569 with spatial index zero at -4 and new amplitudes.
    hi = np.zeros((4, N))
    lo = np.zeros_like(hi)
    vel = np.zeros_like(hi)
    with localcontext() as ctx:
        ctx.prec = 85
        pi = Decimal("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
        root = Decimal(5).sqrt()
        alpha = Decimal(7336+int(20*node))/10000
        probe = Decimal(11)/96
        for j in range(N):
            x = Decimal((96*j+44*N) % (96*N)-48*N)/N
            z, w = x+9, x-9
            if min(abs(z), abs(w)) >= 8:
                continue
            left = abs(z) < 8
            arg = z if left else w
            scale = alpha if left else Decimal(66*sign)/100
            f, g = c.cos_sin(pi*arg/16)
            bump, slope = f**16, -pi*f**15*g
            co, sn = c.cos_sin(scale*bump)
            turn = (-1 if left else 1)*scale*slope
            y = [co-1, sn]
            v = [-sn*turn, co*turn]
            if not left:
                a, b = c.cos_sin(-2*w)
                y.extend([a*bump*probe, b*bump*probe])
                v.extend([(2*a*slope/root+b*root*bump)*probe,
                          (2*b*slope/root-a*root*bump)*probe])
            for k, val in enumerate(y):
                hi[k, j] = float(val)
                lo[k, j] = float(val-Decimal.from_float(hi[k, j]))
                vel[k, j] = float(v[k])
    return hi, lo, vel


def l2sum(a):
    # Sum over time powers of grid L² norms. Leading axis is amplitude.
    norms = np.sqrt(np.sum(a*a, axis=(2, 3))*DX)
    return UP*np.sum(norms, axis=1)+c.TINY


def bend(a):
    # Bound the spatial chord error using one normalized second difference.
    z = .5*(a-np.roll(a, 1, axis=-1))
    z = .5*(z-np.roll(z, -1, axis=-1))
    return UP*6*10/8*(l2sum(z)+4*c.UNIT*l2sum(a))


def radius(a):
    # Maximum vector magnitude on the space-time cell per amplitude power.
    peak = np.max(np.sqrt(np.sum(a*a, axis=2)), axis=2)
    return UP*(np.sum(peak, axis=1)+bend(a))


def coefficients(y, low):
    # Eliminate the large common term before forming powers 1 through 5.
    delta = y-y[2]
    delta[:, 0] += low-low[2]
    eta = np.einsum("ik,k...->i...", C[1:], delta)
    err = 30*c.UNIT*(np.abs(C[1:]) @ (l2sum(delta)+1e-11))+c.TINY
    return eta, err


def bounds(y, low):
    eta, err = coefficients(y, low)
    # Force mismatch incurred by interpolating in amplitude.
    size = UP*(l2sum(eta)+err)
    su = UP*(radius(eta[:, :, :2])+6*err)
    sv = UP*(radius(eta[:, :, 2:])+6*err)
    peak = [2., *(su+sv)]
    mismatch = 0.
    for i, j, k in product(range(6), repeat=3):
        n = i+j+k
        if n >= 6:
            a, b, h = sorted((i, j, k))
            mismatch += (0.08 if n <= 7 else 4.2)*peak[a]*peak[b]*size[h-1]
    mismatch *= 16*UP
    # Jacobian bound at node -1/5, extended uniformly to the entire interval.
    ref = y[2]
    u = ref[0, :2].copy()
    u[0] += 1
    gap = float(np.max(c.mag(c.diff(u))))
    du = radius(ref[None, 1:, :2])[0]+bend(ref[None, :1, :2])[0]
    slack = c.TUBE+1e-8
    more = du+1.2*sum(su)+slack
    high = float(np.max(c.mag(u)))+more
    small = max(0., float(np.min(c.mag(u)))-gap-more)
    probe = radius(ref[None, :, 2:])[0]+1.2*sum(sv)+slack
    assert high < 1.8 and probe < .2
    a, b = 3*high**2+2*probe**2-1, 2*high**2+48*probe**2-1
    top = .5*(a+b+sqrt((a-b)**2+64*high**2*probe**2))+1e-9
    bottom = small**2-1-1e-9
    mass = sqrt(max(1., .5*(top+bottom)))
    growth = UP*max(top-mass**2, mass**2-bottom)/(2*mass)
    assert 1 <= mass < 3 and 0 < growth < 5
    return mass, growth, mismatch


def steps(sign, verbose):
    states = [launch(sign, node) for node in NODES]
    # Launch, jumps, five defect components in 569, and amplitude mismatch.
    budget = np.zeros(8)
    budget[0] = 4e-15
    prior, exponent = 1., 0.
    for tick in range(BASE+2):
        results = [c.slab(state) for state in states]
        y = np.array([r[0] for r in results])
        low = np.array([s[1] for s in states])
        mass, growth, mismatch = bounds(y, low)
        defect = np.max([r[3] for r in results], axis=0)
        x = growth/64
        exponent += x
        budget *= max(1., mass/prior)
        budget[2:-1] += 3.2*defect/64
        budget[-1] += mismatch/64
        budget *= UP*(1+x+x*x/(2*(1-x/3)))
        current = UP*sum(budget)
        assert current < c.TUBE, (tick, current, budget)
        if verbose and (tick+1) % 64 == 0:
            print(sign, (tick+1)//64, "exponent", exponent, "radius", current,
                  "defect", defect, "mismatch", mismatch, flush=True)
        if tick >= BASE:
            yield tick-BASE, y, low, current
        if tick < BASE+1:
            pairs = [c.endpoint(r[0], state[1], r[4])
                     for r, state in zip(results, states, strict=True)]
            states = [s for s, jump in pairs]
            budget[1] += 3.2*max(jump for s, jump in pairs)
        prior = mass
    print(sign, "integrated growth", exponent, "propagated costs", budget, flush=True)


def derivative(v):
    z, weights = v, np.zeros_like(v)
    high = float("inf")
    for k, a in enumerate(c.WEIGHTS):
        weights += ((k+1)*a/4)*z
        z = c.power_step(z)
        high = min(high, 2**(k+1)*(c.norm(z)+1e-13))
    assert c.norm(v) < .6 and c.norm(z) < 1e-11 and high < 1e-9
    return (np.roll(weights, -1, axis=1)-np.roll(weights, 1, axis=1))/(2*DX)


def read(v, w):
    vx = derivative(v)
    intensity = v[0]*v[0]+v[1]*v[1]
    squares = np.sum(w*w)+np.sum(vx*vx)+np.sum(intensity)
    assert squares*DX < .6**2
    e = (.5*squares+4*np.sum(intensity*intensity))*DX
    p = -np.sum(w*vx)*DX
    assert e/CHARGE < 2.49
    return round(1e10*e/CHARGE), round(1e10*p/CHARGE)


def value(y, theta):
    # Detector only. Readout allowance includes the omitted low array.
    pos, rate = y[-1, 2:], 12*y[-1, 2:]
    for j in range(11, 0, -1):
        pos = y[j, 2:]+theta*pos
        rate = j*y[j, 2:]+theta*rate
    return np.array([y[0, 2:]+theta*pos, 64*rate])


def weights(t):
    x = Q(t, 512)
    return np.array([float(prod((x-b)/(a-b) for b in NODES if a != b))
                     for a in NODES])


def curvature(y, low):
    eta, err = coefficients(y, low)
    # Bound the first two amplitude derivatives in the detector energy norm.
    p = eta[:, :, 2:]
    k = np.arange(1, 6)
    vel = 64*np.arange(13)[None, :, None, None]*p
    cost = UP*(102*l2sum(p)+l2sum(vel)+900*err)
    first = UP*np.sum(k*cost)
    second = UP*np.sum(k*(k-1)*cost)
    assert first/512 < .09
    return UP*(4*first**2+2*second)/.065


def powers(start, step, degree):
    x = start+step*np.arange(129)
    return np.array([np.ones_like(x), *np.cumprod(np.tile(x, (degree, 1)), axis=0)])


def intensities(y, low, error):
    # Evaluate the intensity polynomial at 129² sites, with derivative padding.
    result = []
    xs, times = powers(-1., 1/64, 10), powers(0., 1/128, 24)
    for j in SITES:
        signal = y[:, :, 2:, j]
        assert np.max(np.sum(np.abs(signal), axis=(1, 2))) < 1.
        coef = np.einsum("ik,kjl->ijl", C, signal)
        assert np.sum(np.abs(coef)) < 1.
        intensity = np.zeros((11, 25))
        for a, b, k in product(range(6), range(6), range(2)):
            intensity[a+b] += np.convolve(coef[a, :, k], coef[b, :, k])
        values = xs.T @ intensity @ times
        spans = np.arange(11)[:, None]/128+np.arange(25)/256
        pad = UP*np.sum(spans*np.abs(intensity))+.41*error+1e-8
        result.append([np.min(values)-pad, np.max(values)+pad])
    return np.array(result)


def propagate(sign, verbose=False):
    readings = {}
    radius_bound = bend_bound = 0.
    ranges = []
    for j, y, low, error in steps(sign, verbose):
        radius_bound = max(radius_bound, error)
        bend_bound = max(bend_bound, curvature(y, low))
        ranges.append(intensities(y, low, error))
        # Horizontal sides. Use the next polynomial at the middle node.
        for x, z in ((-512, y[0]), (512, y[5])):
            for i in range(1-j, 64):
                readings[64*j+i, x] = read(*value(z, i/64))
        # Vertical sides, including all four corners.
        vw = np.array([value(z, j) for z in y])
        for x in range(-512, 513):
            readings[128*j, x] = read(*np.einsum("i,i...->...", weights(x), vw))
    lower = np.min(ranges, axis=0)[:, 0]
    upper = np.max(ranges, axis=0)[:, 1]
    costs = [radius_bound, 25*radius_bound+1e-6, 250/(8*4096**2),
             bend_bound/(8*512**2)]
    print(sign, "radius, readout, time and amplitude allowances", costs, flush=True)
    controls = [(sign, j, floor(a*1e12), ceil(b*1e12), *(ceil(UP*v*1e12) for v in costs))
                for j, a, b in zip(SITES, lower, upper, strict=True)]
    assert len(readings) == 2304
    return readings, controls


def boundary(readings):
    order = ([(i, -512) for i in range(128)]+[(128, i) for i in range(-512, 512)]
             + [(i, 512) for i in range(128, 0, -1)]+[(0, i) for i in range(512, -512, -1)])
    return [(*key, *readings[1][key], *readings[-1][key]) for key in order]


def geometry(rows, controls):
    points = [(a-x, b-y) for _, _, a, b, x, y in rows]
    winding, closest = 0, 10**20
    for (a, b), (x, y) in zip(points, points[1:]+points[:1], strict=True):
        area = a*y-b*x
        winding += int(b <= 0 < y and area > 0)-int(y <= 0 < b and area < 0)
        length = (a-x)**2+(b-y)**2
        closest = min(closest, a*a+b*b)
        if 0 < a*(a-x)+b*(b-y) < length:
            closest = min(closest, Q(area*area, length))
    costs = [r[5]+max(r[6:]) for r in (controls[0], controls[-1])]
    print("winding", winding, "distance", sqrt(closest)*1e-10, "costs", costs,
          "passes", winding != 0 and 10000*closest > sum(costs)**2)
    for plus, minus in zip(controls[:9], controls[9:], strict=True):
        print("site", plus[1], "gap", max(plus[2]-minus[3], minus[2]-plus[3])*1e-12)


def write(name, header, rows):
    with (ROOT/name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)
    print(name, len(rows))


if __name__ == "__main__":
    reports, controls = {}, []
    for sign in (1, -1):
        reports[sign], entries = propagate(sign, verbose=True)
        controls.extend(entries)
    rows = boundary(reports)
    geometry(rows, controls)
    write("tests.csv", START, rows)
    write("controls.csv", END, controls)
