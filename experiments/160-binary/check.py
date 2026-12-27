"""Audit pulse masks and two-width registers, replay numerical wave tests."""
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import ceil, exp, isclose, pi
from pathlib import Path
import csv
import sys

import numpy as np


if not __debug__:
    raise SystemExit("Checks require assertions.")
HERE = Path(__file__).resolve().parent
CASES = {153: (5, 2, 63, 2*pi, .061, 1.5), 156: (2, 1, 27, 8*pi, .5, 24)}
LABELS = ("smooth", "forward", "reflected", "symmetric")


def data(table, fields):
    with (HERE/(table+".csv")).open(newline="") as source:
        reader = csv.reader(source)
        assert next(reader) == fields.split()
        for row in reader:
            assert len(row) == len(fields.split())
            yield row


def constants():
    polynomial = [0, 0, 0, 10, -15, 6]
    assert sum(F(x, j+1) for j, x in enumerate(polynomial)) == F(1, 2)
    assert sum(F(x*y, i+j+1) for i, x in enumerate(polynomial)
               for j, y in enumerate(polynomial)) == F(181, 462)
    assert F(2, 9)*F(181, 462)-F(1, 81) == F(466, 6237)
    for A, B, G, *_ in CASES.values():
        assert 9*(A+B) <= G
        delta = F(9*G, 16*2304)
        C, Dmax = F(A, 3), F(3*A+2*B, 12)
        gap = F(A*A*B, 8)/F(22, 7)**3
        assert (C+delta)**2*(Dmax+delta)-C*C*Dmax+delta**3 < gap


def atan_reciprocal(n):
    return sum((-1)**j/(D(2*j+1)*D(n)**(2*j+1)) for j in range(65))


def cos_decimal(angle):
    term = value = D(1)
    square = angle**2
    for k in range(1, 59):
        term *= -square/((2*k)*(2*k-1))
        value += term
    return value


def blocks(N, A, B, G):
    # High-precision numerical audit of the floor decisions. Use Machin's
    # formula, an independent cosine series and the double-angle identity.
    with localcontext() as ctx:
        ctx.prec = 75
        circle = 32*atan_reciprocal(5)-8*atan_reciprocal(239)
        floors = [0]
        low = D(0)
        for j in range(1, N):
            c = cos_decimal(circle*min(j, N-j)/N)
            val = D(2)*j/9 + 2*N*(A*(1-c)+B*(1-c*c))/(circle*G)
            lo = int(val)
            frac = val-lo
            assert min(frac, 1-frac) > D("1e-25")
            low = max(low, frac)
            floors.append(lo)
        floors.append(2*N//9)
    forward = [b-a for a, b in zip(floors, floors[1:])]
    third = [int(i % 9 in (4, 0)) for i in range(N)]
    for w in (forward, third):
        assert set(w) == {0, 1} and sum(w)*9 == 2*N
        assert all(x*y == 0 for x, y in zip(w, w[1:]+w[:1]))
    assert all(third[i] == third[(4-i) % N] for i in range(N))
    return (forward, forward[::-1], third), float(low)


def registers(bits, gain):
    n = len(bits)
    encoded = int("".join(map(str, bits[::-1]))*2, 2)
    h, j = n//2, n//4
    long = 2**h-1
    short = 2**j-1
    box = mixed = control = 0
    for i in range(n):
        segment = (encoded >> (n+i+1-h)) & long
        tail = segment >> (h-j)
        x = 9*segment.bit_count()-2*h
        y = 9*tail.bit_count()-2*j
        box += x*x*y
        control += x*x*x
        mixed += (9*segment-2*long)**2*(9*tail-2*short)
    assert control == 0
    return F(box, n)*F(gain, 18*n)**3, mixed


def histories(details):
    masks = data("masks", "case N forward cumulative_error")
    estimates = data("estimates", "case N M label mixed half_window_cube fixed_half_hex")
    all_masks = {}
    scores = Counter()
    for number, (a, b, gain, length, *_) in CASES.items():
        for N in (72, 144, 288, 576, 1152, 2304):
            index, size, word, error = next(masks)
            assert (int(index), int(size)) == (number, N)
            variants, maximum = blocks(N, a, b, gain)
            assert variants[0] == list(map(int, word))
            assert abs(maximum-float(error)) < 1e-10 and 0 <= maximum < 1
            all_masks[number, N] = variants
            for M in (1, 2, 4, 8):
                n = N*M
                boxes, halves, words = [], [], []
                for label, variant in zip(LABELS[1:], variants, strict=True):
                    bits = [bit for bit in variant for _ in range(M)]
                    full = bits+bits[:M]
                    words.append(Counter(tuple(full[t:t+M+1]) for t in range(n)))
                    box, half = registers(bits, gain)
                    ix, size, repeat, name, value, cube, fixed = next(estimates)
                    assert (int(ix), int(size), int(repeat), name) == (number, N, M, label)
                    assert (F(value), int(cube), int(fixed, 16)) == (box, 0, half)
                    boxes.append(box)
                    halves.append(half)
                assert words[0] == words[1] == words[2]
                assert boxes[0] == -boxes[1] and boxes[2] == 0
                assert (max(halves)-min(halves))*2**(M+1) <= 6*n*729*2**(5*n//4)
                if N >= 144:
                    scores["negative", boxes[0] < 0] += 1
                if details and (M == 1 or boxes[0] >= 0):
                    print("160 box", number, N, M, float(boxes[0]))
    assert next(masks, None) is next(estimates, None) is None
    if details:
        print(scores)
    return all_masks


def replay(params, N, M, masks):
    a, b, gain, length, damping, T = params
    n = 8*N*M
    h = length/n
    steps = ceil(2*T/h)
    d, z = T/steps, damping*T/(2*steps)
    index = np.arange(n)
    theta = (index+.5)*(2*pi/n)
    vel = [a*np.sin(theta)+b*np.sin(2*theta)]
    half = (2*np.arange(4)+1)/8
    pulse = 10*half**3-15*half**4+6*half**5
    profile = np.r_[pulse, pulse[::-1]][index % 8]
    for bits in masks:
        vel.append(gain*(np.take(bits, index//(8*M))*profile-1/9))
    velocity = 1j*np.asarray(vel)
    initial = [h*np.vdot(w, w).real/2 for w in velocity]
    speed = (1-z)*velocity
    u = np.ones_like(speed)
    for _ in range(steps):
        u += d*speed
        dx = np.roll(u, -1, axis=1)-u
        force = (dx-np.roll(dx, 1, axis=1))/h**2+u*(1-u.real**2-u.imag**2)
        old = speed
        speed = ((1-z)*old + d*force)/(1+z)
    final = []
    for pos, grad, rate in zip(u, dx/h, (old+speed)/2, strict=True):
        potential = 1-pos.real**2-pos.imag**2
        final.append(h*(np.vdot(grad, grad).real+np.vdot(rate, rate).real
                        +np.dot(potential, potential)/2)/2)
    assert np.max(abs(u[1]-u[2, ::-1])) < 1e-8
    for i, pos in enumerate(u):
        p = np.roll(pos, 1)
        e = pos-p
        cross = (p.conj()*pos).imag
        winding = int(((p.imag <= 0) & (pos.imag > 0) & (cross > 0)).sum()
                      -((pos.imag <= 0) & (p.imag > 0) & (cross < 0)).sum())
        keep = ((e.conj()*p).real < 0) & ((e.conj()*pos).real > 0)
        inside = abs((e[keep].conj()*p[keep]).imag)/abs(e[keep])
        radius = min(abs(pos).min(), inside.min(initial=np.inf))
        delta = abs(pos-(1 if i == 3 else u[0])).max()
        estimate = final[0] if i != 3 else 0.
        estimate += exp(-damping*T)*(initial[i]-(initial[0] if i != 3 else 0.))
        aligned = abs(pos[::-1]-u[0]).max() if i == 2 else delta
        yield winding, radius, delta, initial[i], final[i], estimate, aligned


def trajectories(masks, details, full):
    table = data("trials", "case N M label steps winding radius displacement initial energy estimate aligned")
    scores = Counter()
    for case, params in CASES.items():
        base = {}
        for N in (72, 144, 288, 576):
            for M in (1, 2):
                if full:
                    print("160 replay", case, N, M, flush=True)
                    rerun = replay(params, N, M, masks[case, N])
                winds, errors = [], []
                for label in LABELS:
                    a, size, repeat, name, count, w, *readings = next(table)
                    assert (int(a), int(size), int(repeat), name) == (case, N, M, label)
                    sites = 8*N*M
                    assert int(count) == ceil(2*params[-1]*sites/params[3])
                    winding = int(w)
                    winds.append(winding)
                    values = tuple(map(float, readings))
                    assert all(np.isfinite(v) and v >= 0 for v in values)
                    if full:
                        actual = next(rerun)
                        assert winding == actual[0], (case, N, M, label)
                        for x, y in zip(actual[1:], values, strict=True):
                            assert isclose(x, y, rel_tol=1e-8, abs_tol=1e-8), (case, N, M, label, x, y)
                    radius, directional, start, energy, estimate, delta = values
                    errors.append(delta)
                    assert label == "reflected" or directional == delta
                    assert radius > 0
                    if label == "smooth":
                        scores["smooth", winding == -1] += 1
                        assert delta == 0
                    elif N == 72:
                        base[M, label] = delta
                    elif N == 576:
                        scores["closer", delta < base[M, label]] += 1
                        scores["binary", winding == {"forward": -1, "reflected": 1, "symmetric": 0}[label]] += 1
                        if label == "forward":
                            scores["energy", abs(energy-estimate) < estimate/5] += 1
                        if case == 156:
                            scores["below", energy < .939] += 1
                    if details and (N == 576 or (M == 1 and label == "forward")):
                        print(case, N, M, label, winding, "radius", radius, "aligned error", delta,
                              "original", directional,
                              "E", energy, "prediction", estimate)
                assert abs(errors[1]-errors[2]) < 1e-8
                scores["reflected", winds[1] == -winds[2]] += 1
    assert next(table, None) is None
    if details:
        print(scores)


if __name__ == "__main__":
    constants()
    details = "--details" in sys.argv
    full = "--replay" in sys.argv
    trajectories(histories(details), details, full)
    print("160 verified 12 block words, 144 memory tests and 64 launches",
          "with independent replay" if full else "conditional on saved trajectories")
