"""Split a phase pulse on a rotating background with a uniform phase gradient."""
import csv
from math import asin, cos, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
W = .9                         # rotation frequency at rest
G = 4.5
B = sqrt((G-1+W*W)/16)
C = 32*B*B
SOUND = sqrt(C/(C+4*W*W))
LENGTH, END = 768, 240
WIDTH, EPSILON = 24, 1e-5
COARSE, BASE, FINE, EXTRA = (.25, .1), (.125, .05), (.0625, .025), (.03125, .0125)
CASES = ([(m, 32) for m in (0, 64, 120, 179, 180, 181, 192, 224)]
         + [(192, 16)] + [(m, 8) for m in (185, 186, 192, 198, 199, 224)]
         + [(192, 4), (224, 4)])
BRANCH = ((-1, "against"), (1, "with"))
KEY = "turns wavelength branch"
DISPERSION = KEY+" length w K omega flow sound k long phase group rest_k rest_frequency rest_group"
PACKETS = KEY+(" h dt width epsilon length time theta charge_error "
               "phase group grid_phase grid_group band_group "
               "a_real a_imag b_real b_imag residual measured_phase "
               "peak strength center measured_group")


def background(K, h, dt):
    """Exact angle increment of the finite-difference plane wave."""
    spatial = 2*sin(K*h/2)/h
    return 2*asin(dt*hypot(W, spatial)/2)


def speeds(k, K, sign, h=0., dt=0.):
    """Solve for one acoustic root at a fixed laboratory wave number k > 0."""
    if h:
        theta = background(K, h, dt)
        ct, cx = cos(theta), cos(K*h)
        omega, gradient = sin(theta)/dt, sin(K*h)/h
        kh = sin(k*h)/h
        space = cx*(2*sin(k*h/2)/h)**2
        edge = 2*asin(dt*sqrt(space/ct)/2)/dt
        center = asin(dt*gradient*kh/omega)/dt
    else:
        ct = cx = 1.
        omega, gradient = hypot(W, K), K
        kh, space = k, k*k
        edge, center = k, k*K/omega
    # The determinant is positive at D=0 and negative at P=0.
    assert -edge < center < edge
    a, b = center, sign*edge
    for _ in range(56):
        nu = (a+b)/2
        rate = sin(nu*dt)/dt if dt else nu
        P = space-ct*((2*sin(nu*dt/2)/dt)**2 if dt else nu**2)
        D = omega*rate-gradient*kh
        if P*(P+C) > 4*D*D:
            a = nu
        else:
            b = nu
    dk = cx*kh*(2*P+C)+4*D*gradient*cos(k*h)
    dn = ct*rate*(2*P+C)+4*D*omega*cos(nu*dt)
    return nu/k, dk/dn


def dispersion():
    for turns in range(265):
        K = 2*pi*turns/LENGTH
        omega = hypot(W, K)
        beta, gamma = K/omega, omega/W
        for wave in (32, 16, 8, 4):
            k = 2*pi/wave
            for sign, branch in BRANCH:
                phase, group = speeds(k, K, sign)
                long = (beta+sign*SOUND)/(1+beta*sign*SOUND)
                k0 = gamma*k*(1-beta*phase)
                nu0 = gamma*k*(phase-beta)
                rest = (group-beta)/(1-beta*group)
                yield (turns, wave, branch, LENGTH, W, K, omega, beta, SOUND, k, long,
                       phase, group, k0, nu0, rest)


def band_speed(wave, width, K, sign, h, dt):
    """Approximate the group speed using the pulse's launch power spectrum."""
    carrier = LENGTH//wave
    radius = round(6*LENGTH/(2*pi*width))
    modes = np.arange(max(1, carrier-radius), carrier+radius+1)
    k = 2*pi*modes/LENGTH
    power = np.exp(-((k-2*pi/wave)*width)**2)
    group = [speeds(x, K, sign, h, dt)[1] for x in k]
    return np.average(group, weights=power)


def filter_weights():
    """Pass both acoustic waves and suppress the two higher frequencies."""
    offsets = np.arange(-32, 33)/2
    weights = np.sinc(2.4*offsets/pi)*np.kaiser(len(offsets), 9)
    return weights/weights.sum()


def phase_fit(moments, weights, k):
    """Fit two time frequencies to the filtered complex carrier coefficient."""
    z = np.convolve(moments, weights, "valid")[::2]  # one sample per time unit
    design = np.column_stack((z[1:-1], z[:-2]))
    a, b = np.linalg.lstsq(design, z[2:], rcond=None)[0]
    roots = np.roots([1., -a, -b])
    phase = np.sort(-np.angle(roots)/k)
    residue = abs(z[2:]-a*z[1:-1]-b*z[:-2]).max()/abs(z).max()
    return phase, (a.real, a.imag, b.real, b.imag, residue)


def envelopes(signal, x, width, eps):
    """Measure the two separated lobes, without using predicted directions."""
    spectrum = np.fft.fft(signal)
    spectrum[0] = 0
    spectrum[len(x)//2:] = 0
    power = abs(np.fft.ifft(spectrum))**2
    first = x[np.argmax(power)]
    second = x[np.argmax(power*(abs(x-first) > 3*width))]
    assert abs(first-second) > 5*width
    cut = .5*(first+second)
    for peak, mask in zip(sorted([first, second]), (x < cut, x >= cut)):
        center = np.average(x[mask], weights=power[mask])
        strength = sqrt(4*(x[1]-x[0])*power[mask].sum()/(eps**2*width*sqrt(pi)))
        yield peak, strength, center, center/END


def pulse(turns, wave, h, dt, width, eps):
    """Full nonlinear v dynamics with u identically zero, in fixed lab axes."""
    K, k = 2*pi*turns/LENGTH, 2*pi/wave
    theta = background(K, h, dt)
    n = round(LENGTH/h)
    x = h*(np.arange(n)-n//2)
    carrier = np.exp(-1j*k*x)
    angle = eps*np.exp(-.5*(x/width)**2)*carrier.real
    frame = np.exp(1j*K*x)
    field = B*frame.conj()*np.exp(1j*angle)

    def force(v):
        lap = (np.roll(v, 1)+np.roll(v, -1)-2*v)/(h*h)
        return lap+(G-1-16*abs(v)**2)*v

    # No change in the initial centered velocity relative to the rotation.
    prev = (1-1j*sin(theta))*field+.5*dt*dt*force(field)
    charge = LENGTH*B*B*sin(theta)/dt
    moments, final, error = [], [], 0.
    stride = round(.5/dt)
    assert abs(stride*dt-.5) < 1e-12
    for j in range(round((END+16)/dt)+1):
        if j:
            prev, field = field, 2*field-prev+dt*dt*force(field)
        if j % stride == 0:
            current = (prev.conj()*field).imag.sum()*h/dt
            error = max(error, abs(current/charge-1))
            displacement = (field*frame*np.exp(-1j*j*theta)).imag/B
            moments.append((displacement*carrier).sum())
            if j >= round((END-16)/dt):
                final.append(displacement)
    weights = filter_weights()
    phases, fit = phase_fit(moments, weights, k)
    profile = np.sum(weights[:, None]*np.array(final), axis=0)
    lobes = envelopes(profile, x, width, eps)
    for (sign, branch), phase, lobe in zip(BRANCH, phases, lobes, strict=True):
        yield (turns, wave, branch, h, dt, width, eps, LENGTH, END, theta, error,
               *speeds(k, K, sign), *speeds(k, K, sign, h, dt),
               band_speed(wave, width, K, sign, h, dt), *fit, phase, *lobe)


def trials():
    for grid in (COARSE, BASE, FINE):
        for case in CASES:
            yield *case, *grid, WIDTH, EPSILON
    for case in ((180, 32), (192, 8)):
        yield *case, .125, .025, WIDTH, EPSILON
        yield *case, *EXTRA, WIDTH, EPSILON
        yield *case, *BASE, 32, EPSILON
        yield *case, *BASE, WIDTH, 1e-6
        yield *case, *BASE, WIDTH, 1e-4


def write(name, fields, rows):
    with (HERE/name).open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(fields.split())
        for row in rows:
            writer.writerow(x if isinstance(x, str) else f"{x:.13g}" for x in row)


if __name__ == "__main__":
    write("dispersion.csv", DISPERSION, dispersion())
    write("packets.csv", PACKETS, (row for trial in trials() for row in pulse(*trial)))
