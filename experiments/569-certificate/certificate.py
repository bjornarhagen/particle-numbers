"""Piecewise time polynomials with a posteriori PDE defect bounds.

Only real arrays. No transcendental library accuracy assumption for the
simulation. See README.md for arithmetic assumptions and proofs.
"""

import csv
from decimal import Decimal, localcontext
from fractions import Fraction
from math import ceil, comb, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
N = 3073
RATE = 64
DEGREE = 12
ORDER = 11
DX = 96/N
WAVE = 3.142/DX
UNIT = 1.12e-16
UP = 1.0000001
TINY = 1e-150
TUBE = 5e-5
J = 16*comb(32, 16)/4**16
CHARGE = sqrt(5)*J/900
WEIGHTS = [2*4**k/(k*k*comb(2*k, k)) for k in range(1, ORDER+1)]


def norm(a):
    return UP*sqrt(DX*float(np.sum(a*a)))+TINY


def mag(a):
    return np.sqrt(a[0]*a[0]+a[1]*a[1])


def cos_sin(x):
    assert abs(x) <= 16
    c, s = Decimal(1), x
    t, u = c, s
    for j in range(2, 182, 2):
        t *= -x*x/(j*(j-1))
        u *= -x*x/(j*(j+1))
        c += t
        s += u
    return c, s


def launch(sign):
    # Sample x=-2+96j/N modulo the interval, keeping x=-2 exactly.
    hi = np.zeros((4, N))
    lo = np.zeros_like(hi)
    vel = np.zeros_like(hi)
    with localcontext() as ctx:
        ctx.prec = 85
        pi = Decimal("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
        root = Decimal(5).sqrt()
        for j in range(N):
            x = Decimal((96*j+46*N) % (96*N)-48*N)/N
            z, w = x+Decimal("9.625"), x-9
            if min(abs(z), abs(w)) >= 8:
                continue
            left = abs(z) < 8
            arg = z if left else w
            scale = Decimal(68 if left else 71*sign)/100
            f, g = cos_sin(pi*arg/16)
            bump, slope = f**16, -pi*f**15*g
            c, s = cos_sin(scale*bump)
            turn = (-1 if left else 1)*scale*slope
            y = [c-1, s]
            v = [-s*turn, c*turn]
            if not left:
                a, b = cos_sin(-2*w)
                y.extend([a*bump/30, b*bump/30])
                v.extend([(2*a*slope/root+b*root*bump)/30,
                          (2*b*slope/root-a*root*bump)/30])
            for k, val in enumerate(y):
                hi[k, j] = float(val)
                lo[k, j] = float(val-Decimal.from_float(hi[k, j]))
                vel[k, j] = float(v[k])
    return hi, lo, vel


def diff(a):
    return .5*(a-np.roll(a, 1, axis=1))


def power_step(a, low=None):
    first = diff(a)
    if low is not None:
        first += diff(low)
    return .5*(first-np.roll(first, -1, axis=1))


def spatial(a, low=None):
    # For D with symbol sin^2(xi/2), approximate 4 asin^2(sqrt(D)).
    # Track the errors on every measured D^j a, including the split a0.
    tiny = 0. if low is None else norm(low)
    d = norm(diff(a))+tiny
    err = 4*UNIT*d+TINY
    z = power_step(a, low)
    result = np.zeros_like(a)
    lap_error = 0.
    low_tail = high_tail = float("inf")
    for j, c in enumerate(WEIGHTS, 1):
        b = norm(z)
        high_tail = min(high_tail, 2**j*(b+err))
        low_tail = min(low_tail, 7**j*(b+err))
        result += c*z
        lap_error += c*(err+(ORDER+5)*UNIT*b)
        # Every further normalized difference is contractive.
        err += 3*UNIT*b+TINY
        z = power_step(z)
    lap_error += 10*(norm(z)+err)
    return (-result/(DX*DX), UP*lap_error/DX**2,
            UP*high_tail, UP*low_tail)


def convolution(a, b, j):
    return np.sum(a[:j+1]*b[j::-1], axis=0)


def source(j, y, radial):
    # y represents (Re u - 1, Im u, Re v, Im v).
    prod = convolution(y, y, j)
    x = 2*y[j, 0]+prod[0]+prod[1]
    z = prod[2]+prod[3]
    radial[j, :2] = -x-2*z
    radial[j, 2:] = -2*x-16*z-int(j == 0)
    val = convolution(radial, y, j)
    val[0] += radial[j, 0]
    return val


def envelope(u, v):
    # Majorants in powers of normalized slab time, all coefficients positive.
    x, y = np.convolve(u, u), np.convolve(v, v)
    x[:len(u)] += 2*u
    first = x+2*y
    second = 2*x+16*y
    second[0] += 1
    w = np.convolve(first, u)+np.convolve(second, v)
    w[:len(first)] += first
    return UP*sum(w[DEGREE-1:])*sqrt(96)


def slab(state):
    hi, low, velocity = state
    y = np.empty((DEGREE+1, 4, N))
    radial = np.empty_like(y)
    y[0], y[1] = hi, velocity/RATE
    high_tail = middle_tail = lap_error = curvature = time_error = 0.
    us, vs, masses = [], [], []
    for j in range(DEGREE+1):
        a = y[j]
        lap, err, high, middle = spatial(a, low if not j else None)
        high_tail += high
        middle_tail += middle
        lap_error += err
        b = norm(lap)
        curvature += b+err
        if j < DEGREE-1:
            f = source(j, y, radial)
            y[j+2] = (lap+f)/(RATE**2*(j+1)*(j+2))
            time_error += 4*UNIT*(b+norm(f))
        else:
            time_error += b
        us.append(float(np.max(mag(a[:2]))))
        vs.append(float(np.max(mag(a[2:]))))
        masses.append(norm(a))

    # Spatial linear interpolation controls extrema between grid points.
    u0 = mag(np.array([1+hi[0], hi[1]]))
    gap = 2*float(np.max(mag(diff(hi[:2]))))
    bending = UP*DX**2/8*sqrt(N/96)*curvature
    slack = TUBE+1e-9
    upper = float(np.max(u0))+sum(us[1:])+bending+slack
    lower = max(0., float(np.min(u0))-.5*gap-sum(us[1:])-bending-slack)
    detector = sum(vs)+bending+slack
    assert norm(low) < 1e-12 and upper < 1.75 and detector < .15
    assert middle_tail*sqrt(N/96) < 1e-4
    assert sum(masses) < 30

    # Extremal eigenvalues of the negative force Jacobian on this tube.
    a = 3*upper**2+2*detector**2-1
    b = 2*upper**2+48*detector**2-1
    top = .5*(a+b+sqrt((a-b)**2+64*upper**2*detector**2))+1e-11
    bottom = lower**2-1-1e-11
    mass = sqrt(max(1., .5*(top+bottom)))
    growth = UP*max(top-mass**2, mass**2-bottom)/(2*mass)

    alias = 1.733*(12*high_tail+128*sqrt(N/96)*middle_tail**2)
    tail = envelope(np.array(us), np.array(vs))
    # Bound the sum of L² norms of coefficientwise absolute force majorants.
    u, v = sum(us), sum(vs)
    r = sum(norm(c[:2]) for c in y)
    w = sum(norm(c[2:]) for c in y)
    magnitude = (1+u)*((2+u)*r+2*v*w)+(1+4*u+2*u*u+16*v*v)*w
    force_error = (3*DEGREE+20)*UNIT*magnitude+12*norm(low)
    defects = np.array([lap_error, alias, tail, time_error, force_error])
    assert 1 <= mass < 3 and 0 < growth < 5
    return y, mass, growth, UP*defects, masses


def endpoint(y, oldlow, masses):
    # Add the small increment to the split initial value by TwoSum.
    inc = y[-1].copy()
    speed = DEGREE*y[-1]
    for j in range(DEGREE-1, 0, -1):
        inc += y[j]
        speed += j*y[j]
    inc += oldlow
    hi = y[0]+inc
    z = hi-y[0]
    low = (y[0]-(hi-z))+(inc-z)
    # Bound by number of rounded additions and products per coefficient.
    position_jump = 2*norm(oldlow)
    velocity_jump = 0.
    for j in range(1, DEGREE+1):
        position_jump += (j+2)*masses[j]
        velocity_jump += j*(j+2)*masses[j]*RATE
    jump = UP*UNIT*((WAVE+3)*position_jump+velocity_jump)+TINY
    return (hi, low, speed*RATE), jump


def derivative(v):
    # sin(xi) times the series for xi/sin(xi).
    z = v.copy()
    weights = np.zeros_like(v)
    high = float("inf")
    for k, c in enumerate(WEIGHTS):
        weights += ((k+1)*c/4)*z
        z = power_step(z)
        high = min(high, 2**(k+1)*(norm(z)+1e-14))
    assert norm(v) < .18 and norm(z) < 1e-12 and high < 1e-9
    return (np.roll(weights, -1, axis=1)-np.roll(weights, 1, axis=1))/(2*DX)


def detector_read(y, t):
    # Omission of the low part here is included in the readout allowance.
    v = y[-1, 2:].copy()
    speed = DEGREE*y[-1, 2:]
    for j in range(DEGREE-1, 0, -1):
        v = y[j, 2:]+t*v
        speed = j*y[j, 2:]+t*speed
    v = y[0, 2:]+t*v
    w = speed*RATE
    dx = derivative(v)
    mass = v[0]*v[0]+v[1]*v[1]
    squares = np.sum(w*w)+np.sum(dx*dx)+np.sum(mass)
    assert squares*DX < .169**2
    energy = (.5*squares+4*np.sum(mass*mass))*DX
    momentum = -np.sum(w*dx)*DX
    return energy/CHARGE, momentum/CHARGE


def propagate(sign, verbose=False):
    start, stop = (7424, 7936) if sign > 0 else (6592, 7040)
    state = launch(sign)
    budget = np.array([1e-15, 0., 0., 0., 0., 0., 0.])
    prior = 1.
    exponent = 0.
    valid = True
    table = []
    stride = 512//RATE
    assert RATE*stride == 512 and stop % stride == start % stride == 0
    for tick in range(0, stop, stride):
        oldlow = state[1]
        y, mass, g, defects, sizes = slab(state)
        change = max(1., mass/prior)
        exponent += g/RATE
        # e^x <= 1 + x + x²/(2(1−x/3)), for 0 <= x < 3.
        x = g/RATE
        gain = 1+x+.5*x*x/(1-x/3)
        budget *= change
        budget[2:] += defects/RATE
        budget *= UP*gain
        current = UP*sum(budget)
        valid = valid and current < TUBE
        if tick+stride == 12*512:
            v = np.sum(y[:, 2:, 0], axis=0)
            intensity = float(np.sum(v*v))
            extra = ceil((.31*current+1e-10)*1e12) if valid else -1
        if tick >= start:
            for i in range(stride+int(tick+stride == stop)):
                a, b = detector_read(y, i/stride)
                err = ceil((60*current+1e-6)*1e12) if valid else -1
                table.append((sign, tick+i, round(a*1e10), round(b*1e10), err))
        if tick+stride < stop:
            state, jump = endpoint(y, oldlow, sizes)
            budget[1] += jump
        prior = mass
        if verbose and (tick+stride) % 512 == 0:
            print(sign, (tick+stride)//512, "growth", exponent, "radius", current,
                  "defects", defects, flush=True)
    print("sign", sign, "tube", valid, "exponent", exponent,
          "propagated contributions", budget, "intensity", intensity, flush=True)
    parts = (budget[0], budget[1], sum(budget[2:]))
    controls = (sign, N, RATE, DEGREE, ceil(UP*exponent*1e6),
                *(ceil(UP*x*1e15) for x in parts), round(intensity*1e12), extra)
    return table, controls


def geometry(main):
    plus = [(r[2], r[3]) for r in main if r[0] == 1]
    minus = [(r[2], r[3]) for r in main if r[0] == -1]
    boundary = [(i, 0) for i in range(512)]+[(512, j) for j in range(448)]
    boundary += [(i, 448) for i in range(512, 0, -1)]+[(0, j) for j in range(448, 0, -1)]
    points = [(plus[i][0]-minus[j][0], plus[i][1]-minus[j][1]) for i, j in boundary]
    winding, closest = 0, 10**20
    for (a, b), (c, d) in zip(points, points[1:]+points[:1]):
        cross = a*d-b*c
        winding += int(b <= 0 < d and cross > 0)-int(d <= 0 < b and cross < 0)
        length = (a-c)**2+(b-d)**2
        closest = min(closest, a*a+b*b)
        if 0 < a*(a-c)+b*(b-d) < length:
            closest = min(closest, Fraction(cross*cross, length))
    good = all(0 <= r[4] <= 2*10**9 and r[2] < 238*10**8 for r in main)
    print("winding", winding, "distance", sqrt(closest)*1e-10,
          "worst reported radius", max(r[4] for r in main)*1e-12,
          "conditional certificate", good and winding == -1 and closest > 44600000**2)


def write(name, columns, data):
    with (ROOT/name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(data)
    print(name, len(data))


if __name__ == "__main__":
    rows, controls = [], []
    for sign in (1, -1):
        main, diagnostic = propagate(sign, verbose=True)
        rows.extend(main)
        controls.append(diagnostic)
    geometry(rows)
    write("tests.csv", "rho tick A B error", rows)
    write("controls.csv", "rho N rate degree exponent initial jumps residual intensity error", controls)
