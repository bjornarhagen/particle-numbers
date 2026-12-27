"""Verify rest-frame dispersion and replay each pulse with linear grid dynamics."""
import csv
from math import cos, hypot, isclose, isfinite, pi, sin, sqrt
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import flow


HERE = Path(__file__).resolve().parent
BRANCHES = ("against", "with")
W, C, L = .9, 8.62, 768


def read(name):
    with (HERE/name).open() as f:
        for raw in csv.DictReader(f):
            data = {k: x if k == "branch" else float(x) for k, x in raw.items()}
            assert all(isfinite(x) for k, x in data.items() if k != "branch")
            yield SimpleNamespace(**data)


def dispersion():
    rows = {}
    for r in read("dispersion.csv"):
        key = r.turns, r.wavelength, r.branch
        assert key not in rows and r.w == W and r.length == L
        rows[key] = r
        assert isclose(r.K, 2*pi*r.turns/L) and isclose(r.k, 2*pi/r.wavelength)
        assert isclose(r.omega, hypot(W, r.K)) and isclose(r.flow, r.K/r.omega)
        assert isclose(r.sound, sqrt(C/(C+4*W*W)))
        sign = -1 if r.branch == "against" else 1
        beta, gamma = r.flow, r.omega/W
        assert isclose(r.long, (beta+sign*r.sound)/(1+sign*beta*r.sound))
        # In the rest frame solve the smaller quadratic root as in 25.
        k = gamma*r.k*(1-beta*r.phase)
        p = k*k
        a, b = 2*p+C+4*W*W, p*(p+C)
        s = 2*b/(a+sqrt(a*a-4*b))
        omega = sign*sqrt(s)
        group = (k/omega)*(2*p+C-2*s)/(a-2*s)
        assert isclose(r.rest_k, k) and isclose(r.rest_frequency, omega)
        assert isclose(r.rest_group, group)
        assert abs(gamma*(omega+beta*k)/r.k-r.phase) < 1e-9
        assert abs((beta+group)/(1+beta*group)-r.group) < 1e-9
        assert max(abs(r.phase), abs(r.group), abs(r.long), abs(group)) < 1.
    waves = {32: (180, 181), 16: (182, 185), 8: (186, 199), 4: (204, 252)}
    assert rows.keys() == {(m, w, s) for m in range(265) for w in waves for s in BRANCHES}
    for wave, (first_phase, first_group) in waves.items():
        for m in range(265):
            r = rows[m, wave, "against"]
            assert (r.phase > 0) == (m >= first_phase) == (4*r.K*r.K > r.k*r.k+C)
            assert (r.group > 0) == (m >= first_group)
            assert rows[m, wave, "with"].group > 0
    for j, wave in enumerate((5.62074, 9.85878)):
        assert abs(flow.speeds(2*pi/wave, pi/2, -1)[j]) < 1e-7
    return rows


def rotation(z):
    c, s = cos(z), sin(z)
    return np.array([[c, -s], [s, c]])


def matrices(r, k):
    """Two rotating layers per Fourier mode, including the exact Taylor start."""
    h, dt = r.h, r.dt
    q = 2*pi*r.turns*h/L
    backward = rotation(-r.theta)
    shift = np.exp(1j*k*h)[:, None, None]
    space = (shift*rotation(-q)+shift.conj()*rotation(q)-2*np.eye(2))/(h*h)
    space -= np.diag([W*W+C, W*W])
    step = np.zeros((len(k), 4, 4), complex)
    step[:, :2, :2] = backward@(2*np.eye(2)+dt*dt*space)
    step[:, :2, 2:] = -backward@backward
    step[:, 2:, :2] = np.eye(2)
    init = np.zeros((len(k), 4, 1), complex)
    init[:, 1, 0] = 1
    before = np.eye(2)-sin(r.theta)*np.array([[0, -1], [1, 0]])+.5*dt*dt*space
    init[:, 2:, 0] = (backward.T@before)[:, :, 1]
    return step, init


def replay(left, right):
    """Propagate the pulse spectrum to the same observation time and filter it."""
    width, h, dt = left.width, left.h, left.dt
    n = round(L/h)
    k = 2*pi/left.wavelength
    modes = np.arange(1, n//2)
    modes = modes[abs(2*pi*modes/L-k)*width < 8]
    freq = 2*pi*modes/L
    step, initial = matrices(left, freq)
    state = np.linalg.matrix_power(step, round((left.time-16)/dt))@initial
    jump = np.linalg.matrix_power(step, round(.5/dt))
    filtered = np.zeros(len(modes), complex)
    for w in flow.filter_weights():
        filtered += w*state[:, 1, 0]
        state = jump@state
    # Positive-frequency half of the cosine times its Gaussian envelope.
    a = np.exp(-.5*(width*(freq-k))**2)+np.exp(-.5*(width*(freq+k))**2)
    spectral = np.zeros(n, complex)
    spectral[modes] = filtered*a*width*sqrt(2*pi)/(2*h)
    power = abs(np.fft.fftshift(np.fft.ifft(spectral)))**2
    x = h*(np.arange(n)-n//2)
    mid = .5*(left.peak+right.peak)
    for row, mask in ((left, x < mid), (right, x >= mid)):
        strength = sqrt(4*h*power[mask].sum()/(width*sqrt(pi)))
        center = np.average(x[mask], weights=power[mask])
        assert abs(center-row.center) < .00005 and abs(strength-row.strength) < 2e-6
        assert abs(row.peak-x[mask][np.argmax(power[mask])]) < 1


def track_crest(r):
    """Check the two directions locally on a single lobe of the nonlinear pulse."""
    h, dt, theta = r.h, r.dt, r.theta
    x = np.arange(-L/2, L/2, h)
    frame = np.exp(2j*pi*r.turns*x/L)
    angle = r.epsilon*np.cos(2*pi*x/r.wavelength)*np.exp(-.5*(x/r.width)**2)
    f = sqrt(C/32)*np.exp(1j*angle)*frame.conj()

    def accel(v):
        lap = np.convolve(np.r_[v[-1], v, v[0]], [1, -2, 1], "valid")/h**2
        return lap+(3.5-16*(v.real**2+v.imag**2))*v

    prev = f*(1-1j*sin(theta))+dt**2/2*accel(f)
    samples = []
    for i in range(1, round(256/dt)+1):
        prev, f = f, 2*f-prev+dt**2*accel(f)
        if i % round(.5/dt) == 0 and i*dt >= 204:
            samples.append((f*frame*np.exp(-1j*i*theta)).imag)
    # At t=220 take the tallest crest near the launch point. Track that crest
    # once per time unit using a search radius of one quarter wavelength.
    near = abs(x) < 96
    weights = flow.filter_weights()[:, None]
    positions, centers = [], []
    for i in range(0, 41, 2):
        y = np.sum(weights*samples[i:i+65], axis=0)
        allowed = near if not positions else abs(x-positions[-1]) < 2
        j = np.argmax(y*allowed)
        a, b, c = y[j-1:j+2]
        assert b > a and b > c
        positions.append(x[j]+h*(a-c)/(2*(a-2*b+c)))
        spec = np.fft.fft(y)
        spec[len(x)//2:] = spec[0] = 0
        power = abs(np.fft.ifft(spec))**2
        centers.append(np.average(x[near], weights=power[near]))
    assert np.min(np.diff(positions)) > .028 and np.max(np.diff(centers)) < -.028
    assert abs(centers[-1]-r.center) < .0001
    assert abs(centers[0]+6.280) < .001 and abs(centers[-1]+6.851) < .001
    assert abs(positions[0]+9.622) < .001 and abs(positions[-1]+9.047) < .001


def packets(theory):
    pairs = {}
    for r in read("packets.csv"):
        key = r.turns, r.wavelength, r.h, r.dt, r.width, r.epsilon
        pair = pairs.setdefault(key, {})
        assert r.branch not in pair and r.length == L and r.time == 240
        pair[r.branch] = r
        t = theory[r.turns, r.wavelength, r.branch]
        assert t.phase == r.phase and t.group == r.group
        omega = hypot(W, 2*sin(.5*r.h*t.K)/r.h)
        assert isclose(2*sin(.5*r.theta)/r.dt, omega)
        assert 0 <= r.charge_error < 1e-11
        assert isclose(r.measured_group, r.center/r.time)
        assert abs(r.grid_phase-r.measured_phase) < 1e-7
        assert abs(r.grid_group-r.measured_group) < .00014
        assert abs(r.band_group-r.measured_group) < .00002
        assert .49 < r.strength < .51
        assert 0 <= r.residual < 2e-6

    assert len(pairs) == 61 and pairs.keys() == set(flow.trials())
    for pair in pairs.values():
        left, right = [pair[b] for b in BRANCHES]
        assert right.peak-left.peak > 5*left.width
        k, dk = 2*pi/left.wavelength, 1e-4
        step, _ = matrices(left, np.array([k-dk, k, k+dk]))
        eigenvalues = np.linalg.eigvals(step)
        assert abs(abs(eigenvalues)-1).max() < 1e-8
        frequency = np.sort(-np.angle(eigenvalues)/left.dt)
        fit = [1, -complex(left.a_real, left.a_imag), -complex(left.b_real, left.b_imag)]
        roots = np.roots(fit)
        assert abs(abs(roots)-1).max() < 1e-7
        measured = np.sort(-np.angle(roots)/k)
        for j, r in enumerate((left, right)):
            assert fit[1] == -complex(r.a_real, r.a_imag) and fit[2] == -complex(r.b_real, r.b_imag)
            assert abs(r.measured_phase-measured[j]) < 1e-9
            assert abs(frequency[1, j+1]/k-r.grid_phase) < 1e-8
            group = (frequency[2, j+1]-frequency[0, j+1])/(2*dk)
            assert abs(group-r.grid_group) < 1e-6
        replay(left, right)

    def against(m, wave, h=.0625, eps=1e-5):
        return pairs[m, wave, h, .4*h, 24, eps]["against"]

    assert against(192, 32).measured_group > 0 > against(192, 8).measured_group
    assert against(185, 8).measured_phase < 0 < against(186, 8).measured_phase
    assert against(198, 8).measured_group < 0 < against(199, 8).measured_group
    assert against(180, 32, .25).measured_group > 0 > against(180, 32, .125).measured_group
    track_crest(against(192, 8))
    for m, wave in ((180, 32), (192, 8)):
        fine, extra = [against(m, wave, h) for h in (.0625, .03125)]
        extrapolated = (4*extra.measured_group-fine.measured_group)/3
        continuum = flow.band_speed(wave, 24, 2*pi*m/L, -1, 0., 0.)
        assert abs(extrapolated-continuum) < 1e-6
        assert extra.measured_phase > 0 > extra.measured_group
        small, large = [against(m, wave, .125, eps) for eps in (1e-6, 1e-4)]
        assert abs(large.measured_group-small.measured_group) < 2e-7


if __name__ == "__main__":
    packets(dispersion())
    print("36   Verified 2,120 moving-frame modes and replayed all 61 split pulses")
