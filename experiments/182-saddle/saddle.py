"""Numerical comparison of late winding and six timing forecasts. Run python run.py 182."""
import csv
from fractions import Fraction as F
from math import atan, floor, log, pi, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
FIRST, END = 1688, 6000
H, D, G = 1/16, 1/40, .06/80
Y = np.arange(-96, 97)*H
WINDOW = slice(2960-96, 2960+97)
HEADER = ("role i q W1688 W1940 W2400 W4000 W6000 first last H min_chord peak "
          "resolved local_count changes")
CONTROLS = "power first returns separated pattern depart2 depart5 depart10"
RATES = "t center phi local_k rate tangent global_k global_rate"
SHAPE = "t delta_p global_error local_error global_cos local_cos zero_cos phase_cos"
PREDICTION = "measure power model anchor observed estimate error"


def save(name, header, data):
    with (HERE/(name+".csv")).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(data)


def read165():
    path = HERE/"sweep165.csv"
    if not path.is_file():
        path = HERE.parent/"165-fold"/"sweep.csv"
    with path.open(newline="") as f:
        return {F(r["q"]): int(r["positive"])-int(r["negative"])
                for r in csv.DictReader(f) if r["phase"]=="sweep"}


def terminal(b, u):
    step = np.roll(u, -1)-u
    unit = step/np.where(abs(step)>0, abs(step), 1)
    foot = (-(u.conj()*unit).real).clip(0, abs(step))
    radius = min(abs(u+foot*unit))
    energy = (abs((u-b)/D)**2/2+(step.conj()*(np.roll(b, -1)-b)).real/(2*H**2)
              +(1-abs(u)**2)*(1-abs(b)**2)/4)
    return H*energy.sum(), radius


def simulate(role, i, q, source=None):
    # Match 165. The q tangent is only needed at the selected midpoint.
    x = 1-abs((np.arange(128)+.5)/64-1)
    pulse = x**3*(10+x*(6*x-15))
    mu = 2*pulse.mean()/9
    scale = 2.2*D*(1+G)/sqrt(2*(pulse*pulse).mean()/9-mu*mu)
    mark = np.zeros(27)
    mark[[0, 9, 16, 17, 19]] = 1
    mark[1] = float(q)
    b = 1-1j*scale*(np.kron(mark, pulse)-mu)
    u = np.ones_like(b)
    central = role=="middle"
    if central:
        z = np.zeros_like(b)
        old = z.copy()
        old[128:256] = -1j*scale*pulse
    curve, local, tangent = [], [], []
    peak = 1.
    for n in range(END+1):
        r2 = abs(u)**2
        peak = max(peak, r2.max())
        if not np.isfinite(r2).all() or peak>64:
            return [role, i, q]+[""]*10+[0, "", ""], None, None, None
        if n>=FIRST:
            turns = np.angle(u.conj()*np.roll(u, -1)).sum()/(2*pi)
            curve.append(round(turns))
        if n%10==0 and role in ("minus", "plus", "middle"):
            local.append(u[WINDOW].copy())
            if central:
                tangent.append(z[WINDOW].copy())
        if n==END:
            break
        force = 1-r2
        diagonal = 2-2*(D/H)**2+D**2*force
        if central:
            change = -2*u*(u.conj()*z).real
            new = (diagonal*z+(D/H)**2*(np.roll(z, 1)+np.roll(z, -1))
                   -(1-G)*old+D**2*change)/(1+G)
            old, z = z, new
        b, u = u, (diagonal*u+(D/H)**2*(np.roll(u, 1)+np.roll(u, -1))-(1-G)*b)/(1+G)
    energy, radius = terminal(b, u)
    ok = radius>=1e-6 and abs(turns-curve[-1])<1e-7
    changes = [n+FIRST for n in range(1, len(curve)) if curve[n]!=curve[n-1]]
    record = [role, i, q, *(curve[n-FIRST] for n in (FIRST, 1940, 2400, 4000, END)),
              changes[0] if changes else "", changes[-1] if changes else "",
              energy, radius, sqrt(peak), int(ok), "" if source is None else source[q],
              " ".join(f"{n}={curve[n-FIRST]}" for n in changes)]
    return record, np.array(curve), np.array(local), np.array(tangent)


def search(data):
    source = read165()
    for i in range(65):
        data.append(simulate("grid", i, F(i, 64), source)[0])
    pairs = [(l[2], r[2]) for l, r in zip(data, data[1:])
             if l[13] and r[13] and (l[7], r[7])==(-2, -1)]
    branch = []
    if not pairs:
        return None, branch
    a, b = pairs[-1]
    for j in range(32):
        q = (a+b)/2
        step = simulate("search", j, q)[0]
        branch.append(step)
        if not step[13] or step[7] not in (-2, -1):
            return None, branch
        if step[7]==-2:
            a = q
        else:
            b = q
    return (a+b)/2, branch


def root():
    def residual(p):
        return 216*p-3*pi-2*atan(sqrt(2)*p/sqrt(1-3*p**2))
    lo, hi = .04, .05
    assert residual(lo)<0<residual(hi)
    # Derivative of the atan contribution increases on this interval.
    assert 216>2*sqrt(2)/(sqrt(1-3*hi**2)*(1-hi**2))
    for i in range(60):
        p = (lo+hi)/2
        if residual(p)>0:
            hi = p
        else:
            lo = p
    return -(lo+hi)/2


def speed(k):
    return (sqrt((1+k*k)**2+3*(1-3*k*k)**2)-(1+k*k))/2


def rate(k):
    return sqrt(.03**2+speed(k))-.03


def rms(u):
    return np.sqrt((abs(u)**2).mean(axis=-1))


def minimum(u):
    energy = abs(u)**2
    i = np.argmin(energy[32:-32])+32
    if abs(Y[i])>=4:
        return None
    a, b, c = energy[i-1:i+2]
    curvature = c-2*b+a
    if curvature<=0:
        return None
    d = (a-c)/(2*curvature)
    power = b-curvature*d*d/2
    if power<=0 or 3*power>=2:
        return None
    z = u[i]*(1-abs(d))+u[i+int(np.sign(d))]*abs(d)
    return Y[i]+H*d, np.angle(z)-pi/2, -sqrt(power/2)


def shape(k, c, phi):
    a = sqrt(1-3*k*k)
    z = Y-c
    T = np.tanh(a*z/sqrt(2))
    phase = np.exp(1j*(phi+k*z))
    mode = phase/np.cosh(a*z/sqrt(2))*(1j+3*sqrt(2)*k*a*T/(speed(k)+1.5*a*a))
    return phase*(a*T-1j*sqrt(2)*k), mode


def reference(local, tangent, anchor):
    kg = root()
    rates, profiles = [], []
    for i, (u, v) in enumerate(zip(local, tangent, strict=True)):
        t = i/4
        fit = minimum(u)
        row = [t, None, None, None, None, rms(v), kg, rate(kg)]
        if fit:
            c, phi, k = fit
            row[1:5] = c, phi, k, rate(k)
        rates.append(row)
        if anchor is None or abs(t-anchor)>8:
            continue
        if fit is None or rms(v)==0:
            profiles.append([t]+[None]*7)
            continue
        def cosine(w):
            return abs(np.vdot(w, v).real)/np.linalg.norm(w)/np.linalg.norm(v)
        U, mode = shape(k, c, phi)
        V, global_mode = shape(kg, c, phi)
        profiles.append([t, abs(kg-k), rms(V-u)/rms(u), rms(U-u)/rms(u),
                         cosine(global_mode), cosine(mode), cosine(shape(0, c, phi)[1]), cosine(1j*U)])
    return rates, profiles


def first_reach(values, threshold):
    for i, (a, b) in enumerate(zip(values, values[1:])):
        if a<threshold<=b:
            return (i+(threshold-a)/(b-a))/4


def controls(i, a, b, u, v):
    delta = rms(u-v)/2
    times = [first_reach(delta, x) for x in (.002, .005, .01)]
    agree = a==b
    misses = np.flatnonzero(~agree)
    first = FIRST+misses[0] if len(misses) else None
    turns = np.count_nonzero(~agree[:-1] & agree[1:])
    t = pattern = None
    if agree.any() and not agree[-1]:
        j = np.flatnonzero(agree)[-1]+1
        t = (FIRST+j)*D
        pattern = int((a[j-1:]==-2).all() and (b[j:]==-1).all())
    return [i, first, turns, t, pattern, *times]


def predictions(anchor, prior, rates, gain):
    methods = dict.fromkeys(("global", "zero", "line", "frozen", "local", "tangent"))
    if anchor is None:
        return methods
    methods["global"] = anchor+gain/rates[0][7]
    methods["zero"] = anchor+gain/rate(0)
    if prior is not None:
        methods["line"] = anchor+gain*(anchor-prior)/log(10)

    # Interpolate at the anchor, then continue on the quarter-time mesh.
    i = floor(4*anchor)
    def path(col, transform):
        vals = [transform(row[col]) for row in rates[i:]]
        if len(vals)>1 and 4*anchor>i:
            if vals[0] is None or vals[1] is None:
                vals[0] = None
            else:
                vals[0] += (4*anchor-i)*(vals[1]-vals[0])
        return vals

    def reach(vals, integrate):
        x, t = 0, anchor
        for j, (a, b) in enumerate(zip(vals, vals[1:])):
            if a is None or b is None:
                return None
            next_time = (j+i+1)/4
            total = x+(a+b)/2*(next_time-t) if integrate else b-vals[0]
            if total>=gain:
                return t+(next_time-t)*(gain-x)/(total-x)
            x, t = total, next_time
    local = path(4, lambda v: v)
    if local[0] is not None:
        methods["frozen"] = anchor+gain/local[0]
        methods["local"] = reach(local, True)
    methods["tangent"] = reach(path(5, lambda x: log(x) if x>0 else None), False)
    return methods


def forecasts(times, rates):
    for col in (3, 5, 6, 7):
        name = CONTROLS.split()[col]
        anchor = times[1][col]
        prior = times[0][col]
        for row in times[2:]:
            actual = row[col]
            gain = (row[0]-6)*log(10)
            for method, guess in predictions(anchor, prior, rates, gain).items():
                error = None if actual is None or guess is None else guess-actual
                yield name, row[0], method, anchor, actual, guess, error


def main():
    data = []
    mid, branch = search(data)
    save("search", HEADER, branch)
    controls_all, rates, profiles = [], [], []
    if mid is not None:
        rec, _, local, tangent = simulate("middle", 0, mid)
        data.append(rec)
        for power in range(5, 11):
            offset = F(1, 10**power)
            l, a, u, _ = simulate("minus", power, mid-offset)
            r, b, v, _ = simulate("plus", power, mid+offset)
            data.extend((l, r))
            if a is None or b is None:
                controls_all.append([power]+[None]*7)
            else:
                controls_all.append(controls(power, a, b, u, v))
        if local is not None:
            rates, profiles = reference(local, tangent, controls_all[1][6])
    save("sweep", HEADER, data)
    save("rates", RATES, rates)
    save("profiles", SHAPE, profiles)
    save("controls", CONTROLS, controls_all)
    save("forecasts", PREDICTION, forecasts(controls_all, rates) if rates else [])


if __name__=="__main__":
    main()
