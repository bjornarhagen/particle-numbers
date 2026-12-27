"""Transfer test with binary pulse marks. Regenerate via python run.py 160."""
import csv
from fractions import Fraction as F
from math import ceil, cos, floor, pi
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
SIZES = (72, 144, 288, 576, 1152, 2304)
# index, A, B, gain, length, damping, final time
CASES = ((153, 5, 2, 63, 2*pi, .061, 1.5), (156, 2, 1, 27, 8*pi, .5, 24))


def write(name, header, values):
    with (HERE/(name+".csv")).open("w", newline="") as out:
        stream = csv.writer(out, lineterminator="\n")
        stream.writerow(header.split())
        stream.writerows(values)


def block_masks(N, A, B, gain):
    bits = []
    worst = 0.
    last = 0
    for j in range(1, N+1):
        angle = 2*pi*j/N
        p = (2*j/9+N/(pi*gain)*(A*(1-cos(angle))+B*(1-cos(2*angle))/2)
             if j < N else 2*N/9)
        here = floor(p)
        bits.append(here-last)
        worst = max(worst, abs(here-p))
        last = here
    third = [int(i % 9 in (0, 4)) for i in range(N)]
    return {"forward": bits, "reflected": bits[::-1], "symmetric": third}, worst


def sums(bits, width):
    # Return two integer numerators. For r=1 divide by 9. For r=1/2
    # and normalization 1-r divide by 9 times 2^width.
    a = [9*x-2 for x in bits]
    plain = sum(a[-width:])
    scale = 1 << (width-1)
    half = sum(value << j for j, value in enumerate(a[-width:]))
    for i, value in enumerate(a):
        leaving = a[i-width]
        plain += value-leaving
        half = (half-leaving)//2+value*scale
        yield plain, half


def mixed(blocks, slots, gain):
    bits = [b for b in blocks for _ in range(slots)]
    n = len(bits)
    box = half = control = 0
    for (h, z), (j, t) in zip(sums(bits, n//2), sums(bits, n//4), strict=True):
        box += h*h*j
        control += h**3
        half += z*z*t
    value = F(gain**3*box, n*(18*n)**3)
    return value, control, half


def estimates(number, masks, n, gain):
    for m in (1, 2, 4, 8):
        nums = []
        for label, blocks in masks.items():
            val, ctrl, half = mixed(blocks, m, gain)
            nums.append(half)
            yield number, n, m, label, val, ctrl, hex(half)
        denominator = n*m*9**3*2**(5*n*m//4)
        assert (max(nums)-min(nums))*2**(m+1) <= 6*denominator


def chord(u):
    edge = np.roll(u, -1)-u
    length = np.hypot(edge.real, edge.imag)
    direction = np.zeros_like(edge)
    np.divide(edge.real, length, out=direction.real, where=length > 0)
    np.divide(edge.imag, length, out=direction.imag, where=length > 0)
    along = (-(u.conj()*direction).real).clip(0, length)
    return np.min(abs(u+direction*along))


def energy(u, vel, h):
    slope = (np.roll(u, -1, axis=1)-u)/h
    return h*(.5*abs(vel)**2+.5*abs(slope)**2+.25*(1-abs(u)**2)**2).sum(axis=1)


def experiment(case, N, m, masks):
    number, A, B, gain, length, damping, T = case
    sites = 8*N*m
    h = length/sites
    count = ceil(2*T/h)
    d = T/count
    g = damping*d/2
    slot = 1-abs(2*(np.arange(8)+.5)/8-1)
    pulse = slot**3*(10-15*slot+6*slot**2)
    theta = 2*pi*(np.arange(sites)+.5)/sites
    velocities = [A*np.sin(theta)+B*np.sin(2*theta)]
    for blocks in masks.values():
        z = np.repeat(blocks, m).reshape(-1, 1)*pulse
        velocities.append(gain*(z.ravel()-1/9))
    speed = 1j*np.array(velocities)
    u = np.ones_like(speed)
    older = u-d*(1+g)*speed
    initial = energy(u, speed, h)
    for tick in range(count+1):
        lap = np.roll(u, -1, axis=1)+np.roll(u, 1, axis=1)-2*u
        new = (2*u-(1-g)*older+(d/h)**2*lap+d*d*(1-abs(u)**2)*u)/(1+g)
        if tick == count:
            break
        older, u = u, new
    final = energy(u, (new-older)/(2*d), h)
    for i, label in enumerate(("smooth", *masks)):
        comp = label != "symmetric"
        start = initial[0] if comp else 0.
        end = final[0] if comp else 0.
        expected = end + np.exp(-damping*T)*(initial[i]-start)
        delta = np.max(abs(u[i]-(u[0] if comp else 1)))
        # Keep the original comparison to the forward harmonic. The
        # reflected launch has its own reflected smooth reference.
        aligned = np.max(abs(u[i]-u[0, ::-1])) if label == "reflected" else delta
        winding = np.angle(np.roll(u[i], -1)*u[i].conj()).sum()/(2*pi)
        readings = chord(u[i]), delta, initial[i], final[i], expected, aligned
        yield (number, N, m, label, count, round(winding),
               *(format(x, ".15g") for x in readings))


def run():
    masks, stats, trials = [], [], []
    for case in CASES:
        number, a, b, gain, *_ = case
        for N in SIZES:
            data, worst = block_masks(N, a, b, gain)
            masks.append((number, N, "".join(map(str, data["forward"])), format(worst, ".15g")))
            stats.extend(estimates(number, data, N, gain))
            if N <= 576:
                for m in (1, 2):
                    print("160 trial", number, N, m, flush=True)
                    trials.extend(experiment(case, N, m, data))
    write("masks", "case N forward cumulative_error", masks)
    write("estimates", "case N M label mixed half_window_cube fixed_half_hex", stats)
    write("trials", "case N M label steps winding radius displacement initial energy estimate aligned", trials)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
