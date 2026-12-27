"""One spatial moment, a fixed threshold and certified measurement boxes."""

import csv
from decimal import Decimal, localcontext
from importlib.util import module_from_spec, spec_from_file_location
from math import comb
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
OLD = ROOT/"source569.py"
if not OLD.exists():
    OLD = ROOT.parent/"569-certificate"/"certificate.py"
SPEC = spec_from_file_location("waves", OLD)
c = module_from_spec(SPEC)
old = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    SPEC.loader.exec_module(c)
finally:
    sys.dont_write_bytecode = old

START, STOP = 26368, 31744
SCALE = 10**10
LIMIT = 207451700000
READ_K = 10000000
NODE = np.array([30000, 30000, 4000000])
PANEL = NODE+np.array([80000, 80000, 3760000])


def weights():
    # Grid j in 569 corresponds to s=-2+96j/N.
    values = []
    with localcontext() as ctx:
        ctx.prec = 85
        pi = Decimal("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
        coeff = [Decimal(96*(-1)**(k+1)*comb(96, 48-k))/(k*comb(96, 48)*pi)
                 for k in range(1, 49)]
        for j in range(c.N):
            theta = pi*(96*j-11*c.N)/(48*c.N)
            a, b = c.cos_sin(theta)
            x, y = a, b
            w = Decimal(9)
            for factor in coeff:
                w += factor*y
                x, y = a*x-b*y, a*y+b*x
            values.append(float(w))
    return np.array(values)


def measure(y, theta, t, weight):
    # Horner and the spectral first derivative bound of 569.
    v, w = y[-1, 2:], 12*y[-1, 2:]
    for j in range(11, 0, -1):
        v = y[j, 2:]+theta*v
        w = j*y[j, 2:]+theta*w
    v, w = y[0, 2:]+theta*v, 64*w
    grad = c.derivative(v)
    triple = np.vstack((v, w, grad))
    assert c.norm(triple) < .169
    # Spatial modes above N/5 in the computed triple.
    z = triple
    cut = 1.
    for j in range(1, 12):
        z = c.power_step(z)
        cut = min(cut, c.UP*3**j*(c.norm(z)+1e-14))
    assert cut < 3e-8
    density = .5*np.sum(triple*triple, axis=0)+4*np.sum(v*v, axis=0)**2
    energy = c.DX*np.sum(density)
    momentum = -c.DX*np.sum(w*grad)
    moment = c.DX*np.sum(weight*density)-t*momentum
    vector = [energy/c.CHARGE, momentum/c.CHARGE, moment/c.CHARGE]
    assert vector[0] < 2.48
    return tuple(round(SCALE*x) for x in vector), cut


def trace(sign, weight, verbose=False):
    # One whole pair of trajectories, including all release times of 573.
    state = c.launch(sign)
    radius, prior = 1e-15, 1.
    worst = trim = 0.
    values = []
    for tick in range(0, STOP, 32):
        y, mass, g, defect, sizes = c.slab(state)
        x = g/64
        gain = 1+x+.5*x*x/(1-x/3)
        radius *= max(1., mass/prior)
        radius += sum(defect)/64
        radius *= c.UP*gain
        assert radius < c.TUBE
        if tick >= START:
            worst = max(worst, radius)
            for j in range(32+int(tick+32 == STOP)):
                v, cut = measure(y, j/32, (tick+j)/2048, weight)
                values.append(v)
                trim = max(trim, cut)
        if verbose and (tick+32) % 2048 == 0:
            print(sign, (tick+32)//2048, "radius", radius, flush=True)
        if tick+32 < STOP:
            state, jump = c.endpoint(y, state[1], sizes)
            radius += jump
        prior = mass
    ab_error = c.UP*(60*worst+1e-6)
    k_error = c.UP*(3200*worst+.0002)
    print("sign", sign, "radius", worst, "tail", trim, "AB", ab_error,
          "K", k_error, flush=True)
    assert ab_error < .000003 and k_error < .0004
    return np.array(values, dtype=np.int64)


def code(x, p):
    return ((x << p)+SCALE//2)//SCALE


def boxes(samples, mode, p):
    lo = np.minimum(samples[1:], samples[:-1])-PANEL
    hi = np.maximum(samples[1:], samples[:-1])+PANEL
    if mode:
        lo[:, :2] = code(lo[:, :2], p)
        hi[:, :2] = code(hi[:, :2], p)
    elif p:
        lo[:, :2] = (lo[:, :2] << p)-SCALE//2
        hi[:, :2] = (hi[:, :2] << p)+SCALE//2
    return lo, hi


def compare(positive, negative):
    low, high = positive
    left, right = negative
    plus = np.zeros(len(low), dtype=bool)
    minus = np.zeros(len(left), dtype=bool)
    for i in range(0, len(low), 128):
        clip = slice(i, i+128)
        keep = low[clip, 0, None] <= right[:, 0]
        keep &= low[clip, 1, None] <= right[:, 1]
        keep &= high[clip, 0, None] >= left[:, 0]
        keep &= high[clip, 1, None] >= left[:, 1]
        plus[clip] = keep.any(axis=1)
        minus |= keep.any(axis=0)
    if not plus.any():
        assert not minus.any()
        return (0,)*5
    a = int(low[plus, 2].min())
    b = int(right[minus, 2].max())
    return int(plus.sum()), int(minus.sum()), a, b, min(a-LIMIT, LIMIT-b)


def definite(data, p):
    low, high = data-NODE, data+NODE
    a, b = code(low[:, :2], p), code(high[:, :2], p)
    bit = low[:, 2]-READ_K > LIMIT
    keep = (a == b).all(axis=1) & (bit | (high[:, 2]+READ_K <= LIMIT))
    return [(int(idx)+START, (*a[idx], int(bit[idx]))) for idx in np.flatnonzero(keep)]


def witness(plus, minus, p):
    first = {key: tick for tick, key in reversed(definite(minus, p))}
    for tick, key in definite(plus, p):
        if key in first:
            return tick, first[key], key[-1]
    return -1, -1, -1


def controls(plus, minus):
    answer = []
    for mode in (0, 1):
        for p in ([0] if not mode else [])+list(range(6, 21)):
            bounds = compare(boxes(plus, mode, p), boxes(minus, mode, p))
            pair = witness(plus, minus, p) if mode else (-1,)*3
            row = (mode, p, *bounds, *pair)
            print(*row, flush=True)
            answer.append(row)
    return answer


def save(name, header, data):
    with (ROOT/name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)
    print(name, len(data))


if __name__ == "__main__":
    weight = weights()
    pos, neg = (trace(sign, weight, True) for sign in (1, -1))
    data = np.column_stack((np.arange(START, STOP+1), pos, neg))
    checks = controls(pos, neg)
    save("tests.csv", "t Aplus Bplus kplus Aminus Bminus kminus", data)
    save("controls.csv", "mode p plus minus lower upper margin hitplus hitminus bit", checks)
