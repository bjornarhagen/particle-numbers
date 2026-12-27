"""325. Two-phase quadrature for the slow equations and a separate damped wave replay."""
import argparse
import csv
from fractions import Fraction as Q
import math
from pathlib import Path

import numpy as np


BASE = Path(__file__).resolve().parent
GAMMA = math.sqrt(17/16)
COUNTS = (719, 1438, 2876)
ADJUST = (1/8, 1/2)
LEVELS = (.6, 1., 1.4)


def inputs():
    path = BASE / "bracket.csv"
    if not path.exists():
        path = BASE.parent / "315-tipping" / "bracket.csv"
    with path.open(newline="") as f:
        bounds = {row["quantity"]: tuple(Q(int(row[key]), int(row["units"]))
                                         for key in ("lo", "hi"))
                  for row in csv.DictReader(f)}
    a, b = bounds["speed"]
    return tuple(map(float, (a, (a+b)/2, b))), bounds["direction"]


def projections(s):
    c = 1+s*s
    p, v = (1+s)/2, (1-s)/2
    psi = np.arange(8)[:, None]*(2*math.pi/8)
    tau = np.arange(12)[None, :]*(2*math.pi/12)
    mode = np.exp(1j*psi)
    phase = np.exp(1j*tau)
    lead = mode*(np.cos(tau)+1j*s*np.sin(tau))
    initial = (1-s)*np.sin(tau)*mode/4
    # First fast correction as four functions on the phase torus.
    basis = ((-v*phase+p*phase.conjugate())*mode.conjugate()/(2j),
             (-p**2*phase**2+v**2*phase.conjugate()**2)*mode**2/(4j),
             p*phase*mode/(2j), -v*phase.conjugate()*mode/(2j))
    i = np.array([-1, -1, 1, 1, 2, 2])
    h = np.array([1, -1, 1, -1, 2, -2])
    spatial = np.rint(np.fft.fftfreq(8)*8).astype(int)
    temporal = np.rint(np.fft.fftfreq(12)*12).astype(int)
    divisor = spatial[:, None]**2-temporal[None, :]**2
    inverse = np.divide(1., divisor, where=divisor != 0, out=np.zeros((8, 12)))

    def harmonics(w0, R, rates):
        f0 = (GAMMA**2-R*abs(w0)**2)*w0
        off = np.fft.fft2(f0, norm="forward")*inverse
        first_rate = sum(u*g for u, g in zip(rates, basis))
        prime = np.fft.fft2(first_rate, norm="forward")[i, h]
        return off, prime

    def integral_rates(u, R):
        return (R*u**2, R*u, GAMMA**2-R*(2*u**2+p**2+2*v**2),
                GAMMA**2-R*(2*u**2+v**2+2*p**2))

    off, prime = harmonics(.5+lead, 1., integral_rates(.5, 1.))
    state = np.zeros(24)
    state[:2] = .5, .125
    state[16:18] = -(1-s*s)/8, -(1-s*s)/32-(1-s)/8
    # Solve the two launch equations per spatial frequency, then shift
    # the unknowns to eliminate the second derivative of the first profile.
    for j in (0, 2, 4):
        pair = slice(j, j+2)
        source = off[i[j]]
        value = -source.sum()
        derivative = -prime[pair].sum()-1j*(temporal*source).sum()
        factors = np.array([[1., 1.], 1j*h[pair]])
        start = np.linalg.solve(factors, np.array([value, derivative]))
        state[18+j:20+j] = (start+prime[pair]/(2j*h[pair])).real

    def step(t, state):
        H, V, A, B, cp, cm, X, Vx, Y, Vy, Ac, Bc, E, Ve, J, Vj, M, Vm = state[:18]
        R = math.exp(-.5*t)
        rates = integral_rates(H, R)
        w0 = H+lead
        w1 = initial+1j*Y+sum(a*g for a, g in zip((A, B, cp, cm), basis))
        w2, slope = harmonics(w0, R, rates)
        w2[0, 0] = M
        w2[i, h] = state[18:]-slope/(2j*h)
        w2 = np.fft.ifft2(w2, norm="forward")
        diagonal = GAMMA**2-2*R*abs(w0)**2
        coupling = -R*w0**2
        f1 = diagonal*w1+coupling*w1.conjugate()
        f2 = (diagonal*w2+coupling*w2.conjugate()
              -R*(2*w0*abs(w1)**2+w0.conjugate()*w1**2))
        shifted = (np.fft.fft2(f1, norm="forward")[i, h]/(2j*h)).real
        g = GAMMA**2-R*(H**2+c)
        dg = -R*(2*H*X+1)
        f = R*(H*A+c*B/8)
        df = R*(X*A+H*Ac+(c*Bc+B)/8)
        return np.array([V, g*H, *rates, Vx, g*X+dg*H, Vy, g*Y+s*f,
                         2*R*H*X, R*X, Ve, g*E+dg*X-R*H*(X**2+2*H*E),
                         Vj, g*J+dg*Y+s*df+f/(2*s), Vm, f2.real.mean(), *shifted])/512

    stable = {}
    for it in range(14*512):
        t = it/512
        a = step(t, state)
        b = step(t+1/1536, state+a/3)
        f = step(t+1/768, state-a/3+b)
        g = step(t+1/512, state+a-b+f)
        state += (a+3*b+3*f+g)/8
        t += 1/512
        if t in (8, 9):
            stable[t] = ((GAMMA*state[0]-state[1])*math.exp(GAMMA*t)
                         /(2*(GAMMA-c*math.exp(-t/2))))
        if t in (12, 14):
            earlier = 8 if t == 12 else 9
            estimates = {"b": stable[earlier]}
            for label, idx in (("d", 6), ("y", 8), ("x", 16), ("e", 12), ("j", 14)):
                den = GAMMA+c*math.exp(-t/2) if label in ("d", "y") else GAMMA
                estimates[label] = (GAMMA*state[idx]+state[idx+1])/(2*den*math.exp(GAMMA*t))
            yield (s, t, earlier), estimates


def replay(s):
    # Integrate in fast time. The original field and its fast time
    # derivative have the same step on each row.
    cases = [(n, sign*k) for n in COUNTS for k in ADJUST for sign in (1, -1)]
    n, k = np.array(cases).T
    size = 24
    z = np.empty((2, len(n), size), complex)
    psi = np.arange(size)*(2*math.pi/size)
    unit = np.cos(psi)+1j*np.sin(psi)
    z[0] = .5+unit
    z[1] = ((1j-1/n)*np.sqrt(s**2+4*k/n))[:, None]*unit
    lap = -np.minimum(np.arange(size), size-np.arange(size))**2
    sizes = (2, 4, 6, 8)
    weights = [float(math.prod(Q(m*m, m*m-i*i) for i in sizes if i != m))
               for m in sizes]
    steps = np.floor(12/(math.pi/8/n)).astype(int)
    data = np.empty((len(n), steps[-1]+1, 2))
    data[:, 0] = .5, 1.
    j = offset = 0
    for end in sorted(set(steps)):
        scale = (4/n[offset:])[:, None]
        drag, force = scale/2, scale**2

        def rhs(state):
            u, v = state
            out = np.empty_like(state)
            out[0] = v
            out[1] = np.fft.ifft(np.fft.fft(u)*lap)-drag*v
            out[1] += force*(1-u.real**2-u.imag**2)*u
            return out

        while j < end:
            start = rhs(z)
            new = np.zeros_like(z)
            for m, weight in zip(sizes, weights):
                step = math.pi/(32*m)
                x, y = z, z+step*start
                for _ in range(m-1):
                    x, y = y, x+2*step*rhs(y)
                new += weight*(x+y+step*rhs(y))/2
            z = new
            j += 1
            growth = np.exp(j*(math.pi/32)/n[offset:])
            data[offset:, j, 0] = abs(np.mean(z[0], axis=1))*growth
            data[offset:, j, 1] = abs(np.mean(z[0]*unit.conjugate(), axis=1))*growth
        cut = int(np.count_nonzero(steps == end))
        z = z[:, cut:]
        offset += cut
    return {case: data[i, :steps[i]+1] for i, case in enumerate(cases)}


class Tests:
    def __init__(self):
        self.deltas = {}
        self.conflicts = []
        self.unresolved = []
        self.failures = []
        self.hits = 0

    def compare(self, key, field, x, y, limit):
        if x is None or y is None:
            delta = 0 if x is y else math.inf
        else:
            delta = float(abs(x-y))
        self.deltas[field] = max(self.deltas.get(field, 0), delta)
        if delta <= limit:
            return True
        self.conflicts.append((key, field, x, y))
        return False

    def predict(self, key, label, valid, results):
        a, b = results
        if not valid or a != b:
            self.unresolved.append((key, label))
        elif a:
            self.hits += 1
        else:
            self.failures.append((key, label))


def load(name, header, indices):
    data = {}
    with (BASE / name).open(newline="") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == header.split()
        for record in reader:
            assert None not in record and None not in record.values()
            row = {k: float(v) if v else None for k, v in record.items()}
            assert all(math.isfinite(v) if v is not None else k in ("plus", "minus", "delta")
                       for k, v in row.items())
            key = tuple(row.pop(k) for k in indices.split())
            assert key not in data
            data[key] = row
    return data


def model(est, k, q, tail=True, sensitivity=True):
    b, d, y, x, e, j = (est[key] for key in ("b", "d", "y", "x", "e", "j"))
    magnitude = abs(complex(k*d, y))
    # Form both rotated horizontal projections before differencing.
    lengths = []
    for sign in (k, -k):
        rotation = complex(sign*d, -y)/magnitude
        residue = x+complex(k*k*e, sign*j) if sensitivity else x
        offset = (b*magnitude/q if tail else 0)+q*residue/magnitude
        lengths.append((rotation*offset).real)
    length = 4*(lengths[0]-lengths[1])
    return -length/(GAMMA*q), length, -2*length/(1+q)**2


def controls(speeds, bounds, scores, details):
    old = load("coefficients.csv", "s T S b d y x e j", "s T S")
    new = dict(pair for s in speeds for pair in projections(s))
    assert old.keys() == new.keys() and len(old) == 6
    valid = {}
    for key in old:
        pair = old[key], new[key]
        ok = {}
        for field in old[key]:
            tol = .00001 if field == "b" else .000002
            ok[field] = scores.compare(key, field, old[key][field], new[key][field], tol)
            if field != "d":
                sign = -1 if field == "j" else 1
                scores.predict(key, field+" sign", ok[field], (p[field]*sign > 0 for p in pair))
        scores.predict(key, "direction", ok["d"] and ok["y"],
                       (p["y"] != 0 and bounds[0] < p["d"]/p["y"] < bounds[1] for p in pair))
        valid[key] = ok
    for field in old[key]:
        limit = .005 if field == "b" else (.000005 if field in ("d", "y") else .00010)
        spread = [np.ptp([p[field] for p in table.values()]) for table in (old, new)]
        scores.predict("spread", field, all(row[field] for row in valid.values()),
                       (r < limit for r in spread))
        if details:
            print("Spread", field, *spread)
    for k in ADJUST:
        for a in LEVELS:
            estimates = [[model(table[key], k, a)[0] for key in old] for table in (old, new)]
            agree = all(all(row.values()) for row in valid.values())
            for x, y in zip(*estimates):
                agree &= scores.compare((k, a), "forecast control", x, y, .004)
            scores.predict((k, a), "time spread", agree, (np.ptp(v) < .06 for v in estimates))
            if details:
                print("Scaled time range", k, a, min(estimates[0]), max(estimates[0]))
    ref = (speeds[1], 14, 9)
    print("Driver coefficients", old[ref])
    print("Independent coefficients", {k: float(x) for k, x in new[ref].items()})
    return (old[ref], new[ref]), all(valid[ref].values())


def crossing(data, dt, t, a):
    start = math.ceil((t-.13)/dt)
    stop = math.floor((t+.13)/dt)
    for j in range(start, stop):
        x, y = data[j:j+2, 0]
        if x < a <= y:
            return (j+(a-x)/(y-x))*dt
    return None


def profile(key, est, data):
    n, k, a = key
    dt = math.pi/(8*n)
    q0 = math.hypot(k*est["d"], est["y"])*4/n
    t = math.log(a/q0)/GAMMA
    phase_tick = 32*int(t/(32*dt)+.5)
    q = q0*math.exp(GAMMA*phase_tick*dt)
    row = {"t": t, "tick": phase_tick, "q": q}
    row["prediction"] = model(est, k, a)[0]
    row["bias"] = model(est, k, a, False, False)[0]
    row["fixed"] = model(est, k, a, True, False)[0]
    row["no_tail"] = model(est, k, a, False, True)[0]
    _, row["length_prediction"], row["gap_prediction"] = model(est, k, q)

    for name, sign in (("plus", k), ("minus", -k)):
        if isinstance(data, dict) and (n, sign) in data:
            series = data[n, sign]
            row[name] = crossing(series, dt, t, a)
            row["m_"+name], row["w_"+name] = series[phase_tick]
        else:
            for field in (name, "m_"+name, "w_"+name):
                row[field] = data[field]
    plus, minus = row["plus"], row["minus"]
    row["delta"] = None if None in (plus, minus) else n*(plus-minus)
    row["length"] = n*(row["m_plus"]-row["m_minus"])
    gaps = [(1+row["w_"+name])/(1+row["m_"+name])-1 for name in ("plus", "minus")]
    row["gap"] = n*(gaps[0]-gaps[1])
    return row


def check_row(key, saved, data, coeff, stable, scores, details):
    n, k, a = key
    formulas = profile(key, coeff[0], saved)
    replayed = profile(key, coeff[1], data)
    assert saved.keys() == formulas.keys() == replayed.keys()
    agree = {}
    for field, x in saved.items():
        expected = formulas[field]
        assert (x is None and expected is None) or math.isclose(x, expected, abs_tol=1e-9)
        if field == "tick":
            tol = 0.
        elif field in ("t", "plus", "minus", "q", "m_plus", "m_minus", "w_plus", "w_minus"):
            tol = .00001
        else:
            tol = .012
        agree[field] = scores.compare(key, field, x, replayed[field], tol)
    paired = saved, replayed
    ok_time = stable and all(agree[f] for f in ("t", "plus", "minus", "delta", "prediction"))
    ok_length = stable and all(agree[f] for f in ("t", "tick", "m_plus", "m_minus", "q",
                                                 "length", "length_prediction"))
    ok_gap = ok_length and all(agree[f] for f in ("w_plus", "w_minus", "gap", "gap_prediction"))
    for field, pred, sign, ok in (("delta", "prediction", 1, ok_time),
                                   ("length", "length_prediction", -1, ok_length),
                                   ("gap", "gap_prediction", 1, ok_gap)):
        limit = .035 if n == 2876 else .10
        scores.predict(key, field+" sign", ok,
                       (r[field] is not None and sign*r[field] > 0 for r in paired))
        scores.predict(key, field+" accuracy", ok,
                       (r[field] is not None and abs(r[field]-r[pred]) <= limit*abs(r[pred])
                        for r in paired))
    if a == 1:
        for alt in ("bias", "fixed", "no_tail"):
            scores.predict(key, "beats "+alt, ok_time and agree[alt],
                           (r["delta"] is not None and
                            abs(r["delta"]-r["prediction"]) < abs(r["delta"]-r[alt])
                            for r in paired))
    if details:
        cols = ("delta", "prediction", "length", "length_prediction", "gap", "gap_prediction")
        print(key, "observed / predicted (time, length, gap)",
              *("missing" if saved[f] is None else round(saved[f], 7) for f in cols))
    return np.array([r["delta"] for r in paired], float), ok_time


def check(details):
    speeds, bounds = inputs()
    scores = Tests()
    coeff, stable = controls(speeds, bounds, scores, details)
    saved = load("profiles.csv", "n k a t plus minus delta prediction bias fixed no_tail tick q "
                 "m_plus w_plus m_minus w_minus length length_prediction gap gap_prediction",
                 "n k a")
    data = replay(speeds[1])
    assert all(np.isfinite(samples).all() for samples in data.values())
    for n in COUNTS:
        for k in ADJUST:
            values, good = {}, {}
            for a in LEVELS:
                key = n, k, a
                values[a], good[a] = check_row(key, saved.pop(key), data, coeff, stable,
                                               scores, details)
            if k == ADJUST[0]:
                small, valid = values[1]/k, good[1]
            else:
                scores.predict(n, "fall per k", good[1] and valid, values[1]/k < .8*small)
            observed = values[.6]-values[1.4]
            prediction = np.array([-8*k*p["d"]*p["b"]*(1/.6**2-1/1.4**2)/GAMMA for p in coeff])
            ok = good[.6] and good[1.4]
            ok &= scores.compare((n, k), "contrast", *observed, .012)
            ok &= scores.compare((n, k), "contrast prediction", *prediction, .012)
            scores.predict((n, k), "tail sign", ok, observed > 0)
            scores.predict((n, k), "tail accuracy", ok,
                           abs(observed-prediction) <= .15*abs(prediction))
            if details:
                print("Tail contrast", n, k, observed[0], prediction[0])
    assert not saved
    print("325 checked six slow projections and 18 paired readings from 12 wave launches.")
    print("Largest differences", scores.deltas)
    print("Excess grid differences", len(scores.conflicts), scores.conflicts)
    print("Hits", scores.hits)
    print("Misses", len(scores.failures), scores.failures)
    print("Unresolved", len(scores.unresolved), scores.unresolved)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
