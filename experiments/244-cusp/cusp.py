"""Test the next term of the local crossing and fold laws in 241."""
import csv
import importlib.util
from math import sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent/"241-branch"
source = HERE/"branch241.py"
spec = importlib.util.spec_from_file_location("fourier241", source if source.exists() else PREVIOUS/"branch.py")
wave = importlib.util.module_from_spec(spec)
spec.loader.exec_module(wave)
K0 = 2/(3*sqrt(3))
COEFF, FOLDS, EVENTS, CONTROLS = [], [], [], []


def measure(sim, b):
    """Field derivatives at the center with c varied at fixed time."""
    delta = 2.**-10
    first = np.array([1, -8, 0, 8, -1])/(12*delta)
    second = np.array([-1, 16, -30, 16, -1])/(12*delta**2)

    def sample(amp):
        u = sim.wave(amp)
        t, = sim.descending(u[:, :1])[0]
        i = int(t*sim.rate)
        time = [wave.weights(wave.LT, t*sim.rate-i, j)*sim.rate**j for j in range(3)]
        space = [wave.weights(wave.LX, 0., j)/sim.dx**j for j in range(6)]
        patch = u[np.ix_(i+wave.T, wave.X%sim.n)]
        samples = np.array([patch if j==0 else
                            sim.wave(amp, j*delta)[np.ix_(i+wave.T, wave.X%sim.n)]
                            for j in range(-2, 3)])
        change = np.einsum("j,jtu->tu", first, samples)

        def f(t, x, c=0):
            return time[t] @ (change if c else patch) @ space[x]

        v = f(1, 0).real
        H = -f(0, 2).real/(2*v)
        K = -(f(0, 4)/24+H*f(1, 2)/2+H*H*f(2, 0)/2).real/v
        M = -f(0, 1, 1).real/v
        B = (f(0, 3)/6+H*f(1, 1)).imag
        E = (f(0, 5)/120+H*f(1, 3)/6+K*f(1, 1)+H*H*f(2, 1)/2).imag
        F = (f(0, 2, 1)/2+H*f(1, 0, 1)+M*f(1, 1)).imag
        V = (f(1, 2)/2+H*f(2, 0)).real
        return dict(t=t, v=v, H=H, s=f(0, 1).imag, D=f(0, 0, 1).imag, B=B, K=K, M=M, E=E, F=F, V=V)

    data = [sample(b+j*delta) for j in range(-2, 3)]
    center = data[2]
    derivatives = {k+"1":first @ [r[k] for r in data] for k in ("B", "H", "v", "D")}
    s2 = second @ [r["s"] for r in data]
    A = -first @ [r["s"] for r in data]
    X = sqrt(A/center["B"])
    C = K0*A*X/abs(center["D"])
    G = -center["H"]*X**2
    pars = dict(n=sim.n, b=b, **center, **derivatives, s2=s2, A=A, X=X, C=C, G=G)
    neg = -1/sqrt(3)
    pieces = correction(pars, neg, 1.)[0]/K0
    pars.update(zip(("k_s", "k_B", "k_E", "k_D", "k_F"), pieces))
    pars["kappa"] = sum(pieces)
    COEFF.append(pars)
    return pars


def correction(s, y, rho):
    a, x, c = s["A"], s["X"], s["C"]
    f = np.array([s["s2"]*y/(2*a), s["B1"]*x**2*y**3/a, s["E"]*x**4*y**5/a,
                  s["D1"]*c*rho/(a*x), s["F"]*x*c*y*y*rho/a])
    fy = (s["s2"]/2+3*s["B1"]*x**2*y**2+5*s["E"]*x**4*y**4+2*s["F"]*c*x*y*rho)/a
    g = -(s["H1"]*x*x*y*y+s["K"]*(x*y)**4+s["M"]*x*c*y*rho)/s["G"]
    h = (s["v1"]+s["V"]*x*x*y*y)/s["v"]
    return f, fy, g, h


def predictions(s, rho, mu):
    poly = np.roots([1, 0, -1, -K0*rho])
    for y in sorted(z.real for z in poly if abs(z.imag)<1e-10):
        f, fy, g, h = correction(s, y, rho)
        jac = 3*y*y-1
        y1 = -sum(f)/jac
        lead = np.array([y, y*y, jac])
        yield lead, lead+mu*np.array([y1, 2*y*y1+g, 6*y*y1+fy+h*jac])


def bisect(fun, a, b):
    fa, fb = fun(a), fun(b)
    if fa*fb>0:
        raise ValueError(f"no sign change over {a},{b}")
    while b-a>1e-10:
        mid = (a+b)/2
        if fa*fun(mid)<=0:
            b = mid
        else:
            a = mid
    return (a+b)/2


def trial(sim, s, power, T, rho, w):
    mu = 2.**-power
    b, c = s["b"]+mu, rho*s["C"]*mu**1.5
    u = sim.wave(b, c)
    normal = s["A"]*s["X"]*mu**1.5
    worst, speed = 0., -np.inf

    def curve(y):
        nonlocal worst, speed
        x = y*s["X"]*sqrt(mu)
        t = T+s["H"]*x*x
        for _ in range(8):
            z, v, r = sim.local(u, t, x)
            if abs(z.real)<1e-14:
                break
            t -= z.real/v.real
        z, v, r = sim.local(u, t, x)
        worst, speed = max(worst, abs(z.real)), max(speed, v.real)
        if worst>=1e-10 or speed>=-.1:
            raise ValueError((b, c, t, x, worst, speed))
        J = wave.det(v, r)
        return z.imag/normal, J/v.real, t, J

    grid = np.linspace(-1.5, 1.5, 65)
    slopes = np.array([curve(y)[1] for y in grid])
    locs = np.where(np.diff(slopes>0))[0]
    if len(locs)!=2 or slopes[0]<=0 or slopes[-1]<=0:
        raise ValueError(f"unexpected extrema at {b},{c}: {locs}")
    peak, low = [bisect(lambda y:curve(y)[1], grid[j], grid[j+1]) for j in locs]
    assert peak<0<low
    points = [-1.5, peak, low, 1.5]
    vals = [curve(y)[0] for y in points]
    roots = [bisect(lambda y:curve(y)[0], points[j], points[j+1])
             for j in range(3) if vals[j]*vals[j+1]<0]
    attrs = dict(n=sim.n, power=power, rho=rho, w=w)
    preds = list(predictions(s, rho, mu)) if w=="" else []
    for j, y in enumerate(roots):
        _, _, t, J = curve(y)
        a, d = preds[j] if len(preds)==len(roots) else ([""]*3, [""]*3)
        EVENTS.append(dict(**attrs, rank=j, x=s["X"]*sqrt(mu)*y, t=t, J=J, y=y,
                           delay=(T-t)/(s["G"]*mu), jac=J/(s["v"]*s["A"]*mu),
                           y0=a[0], delay0=a[1], jac0=a[2], y1=d[0], delay1=d[1], jac1=d[2]))
    FOLDS.append(dict(**attrs, b=b, c=c, T=T, peak=peak, low=low, left=vals[0], high=vals[1],
                      bottom=vals[2], right=vals[3], Z=vals[1] if rho>=0 else -vals[2],
                      residual=worst, max_v=speed, count=len(roots)))


def run(sim, bstar):
    s = measure(sim, bstar)
    k = s["kappa"]

    def score(p, name, observed, reference, passed):
        CONTROLS.append(dict(n=sim.n, power=p, test=name, value=observed,
                             reference=reference, passed=int(passed)))

    score(0, "fold_sign", k, 0, k<0)
    score(0, "omit_E", k-s["k_E"], k, abs(s["k_E"])>.2*abs(k))
    for p in (11, 13):
        mu = 2.**-p
        T, = sim.descending(sim.wave(bstar+mu)[:, :1])[0]
        start = len(EVENTS)
        for rho in (0., .5, -.5, 1.25, -1.25):
            trial(sim, s, p, T, rho, "")
        records = EVENTS[start:]
        for variable in ("y", "delay", "jac"):
            lead, refined = (max(abs(r[variable]-r[variable+suffix]) for r in records)
                             for suffix in ("0", "1"))
            score(p, variable, refined, lead, 3*refined<lead)
        pair = records[2]["delay"]-records[1]["delay"]
        model = records[2]["delay1"]-records[1]["delay1"]
        score(p, "gap", model, pair, abs(model/pair-1)<.01)
        if k<0 and 1+1.2*k*mu>0:
            for sign in (1, -1):
                for w in (0., .8, 1.2):
                    trial(sim, s, p, T, sign*(1+w*k*mu), w)
                z1, z2 = FOLDS[-2]["Z"], FOLDS[-1]["Z"]
                estimate = k*(.8-.4*z1/(z2-z1))
                score(p, f"fold_{sign}", estimate, k, abs(estimate/k-1)<.1)
        print(f"Completed n={sim.n}, power={p}", flush=True)


if __name__=="__main__":
    table = HERE/"axis241.csv"
    with (table if table.exists() else PREVIOUS/"axis.csv").open() as f:
        centers = {int(r["n"]):float(r["b"]) for r in csv.DictReader(f) if r["stage"]=="star"}
    for size in (256, 512):
        run(wave.Fourier(size), centers[size])
    for name, rows in (("coefficients", COEFF), ("folds", FOLDS), ("events", EVENTS),
                       ("controls", CONTROLS)):
        wave.save(name, rows)
