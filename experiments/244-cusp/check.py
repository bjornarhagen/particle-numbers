"""Audit the 244 forecasts and optionally replay by a separate wave and root calculation."""
import argparse
import csv
import importlib.util
from math import acos, acosh, cos, cosh, pi, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"241-branch"
STEP = 1/1024
K = 2/(3*sqrt(3))


def load_solver():
    file = HERE/"check241.py"
    spec = importlib.util.spec_from_file_location("independent241", file if file.exists() else OLD/"check.py")
    solver = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(solver)
    return solver


def derivative(a, order=1):
    l, m, r = a[2], a[1]+a[3], a[0]+a[4]
    if order==1:
        return (8*(a[3]-a[1])-(a[4]-a[0]))/(12*STEP)
    return (16*m-r-30*l)/(12*STEP**2)


def independent_scale(fd):
    b = fd.calibration()["b"]

    def data(amp):
        u = fd.evolve(amp)
        d = fd.axis(amp, u)
        i = round(d["t"]/fd.DT)

        def spatial_time_patch(arr):
            return arr[np.ix_(i+fd.SITES, fd.SITES)]

        samples = [spatial_time_patch(u if l==0 else fd.evolve(amp, l*STEP)) for l in range(-2, 3)]
        changes = derivative(samples)
        wt = np.stack([fd.basis(d["t"]/fd.DT-i, j)/fd.DT**j for j in range(3)])
        wx = np.array([[p.deriv(j)(0.)/p(k) for k, p in zip(fd.SITES, fd.P)] for j in range(6)])
        wx /= fd.H**np.arange(6)[:, None]
        z = wt@samples[2]@wx.T
        w = wt@changes@wx.T
        h, v = d["H"], d["v"]
        d["K"] = -(z[0, 4]+12*h*z[1, 2]+12*h*h*z[2, 0]).real/(24*v)
        d["M"] = -w[0, 1].real/v
        d["E"] = (z[0, 5]/120+(z[1, 3]/6+z[2, 1]*h/2)*h+d["K"]*z[1, 1]).imag
        d["F"] = (w[0, 2]/2+w[1, 0]*h+d["M"]*z[1, 1]).imag
        d["V"] = z[1, 2].real/2+h*z[2, 0].real
        d["D"] = w[0, 0].imag
        return d

    samples = [data(b+j*STEP) for j in range(-2, 3)]
    s = dict(samples[2], b=b)
    for key in ("v", "B", "H", "D", "s"):
        s[key+"1"] = derivative([r[key] for r in samples])
    s["A"] = -s["s1"]
    s["s2"] = derivative([r["s"] for r in samples], 2)
    s["X"] = sqrt(s["A"]/s["B"])
    s["C"] = -K*s["A"]*s["X"]/s["D"]
    s["G"] = -s["H"]*s["X"]**2
    parts = terms(s, -1/sqrt(3), 1)[0]/K
    s.update(zip(("k_s", "k_B", "k_E", "k_D", "k_F"), parts))
    s["kappa"] = sum(parts)
    return s


def terms(s, y, rho):
    # Evaluate corrections in the physical position and cosine scales.
    x = s["X"]*y
    c = s["C"]*rho
    a = s["A"]
    q = np.array([s["s2"]*x/2, s["B1"]*x**3, s["E"]*x**5, s["D1"]*c, s["F"]*c*x*x])
    qx = s["s2"]/2+3*s["B1"]*x*x+5*s["E"]*x**4+2*s["F"]*x*c
    delay = -(s["H1"]*x*x+s["K"]*x**4+s["M"]*x*c)/s["G"]
    speed = (s["v1"]+s["V"]*x*x)/s["v"]
    return q/(a*s["X"]), qx/a, delay, speed


def predict(s, rho, mu):
    if abs(rho)<1:
        ys = sorted(2/sqrt(3)*cos((acos(rho)+j*2*pi)/3) for j in range(3))
    else:
        ys = [np.sign(rho)*2/sqrt(3)*cosh(acosh(abs(rho))/3)]
    for y in ys:
        corr, diff, delay, speed = terms(s, y, rho)
        slope = 3*y**2-1
        change = -mu*sum(corr)/slope
        yield ([y, y*y, slope], [y+change, y*y+2*y*change+mu*delay,
                                slope+6*y*change+mu*(diff+slope*speed)])


def launches(s):
    for p in (11, 13):
        for r in (0., .5, -.5, 1.25, -1.25):
            yield p, r, ""
        if s["kappa"]<0 and 1+1.2*s["kappa"]/2**p>0:
            for sign in (1, -1):
                for w in (0., .8, 1.2):
                    yield p, sign*(1+w*s["kappa"]/2**p), w


def replay(fd, s):
    records = []
    for p, rho, w in launches(s):
        mu = 2.**-p
        b, c = s["b"]+mu, s["C"]*mu**1.5*rho
        u = fd.evolve(b, c)
        if rho==0:
            center = fd.axis(b, u)["t"]

        def curve(y):
            x = sqrt(mu)*s["X"]*y
            t = center-mu*s["G"]*y*y
            for _ in range(10):
                u0, vel, tan = fd.at(u, t, x)
                if abs(u0.real)<1e-14:
                    break
                t -= u0.real/vel.real
            assert abs(u0.real)<1e-10 and vel.real<-.1
            det = (vel.conjugate()*tan).imag
            return u0.imag, det/vel.real, (center-t)/(mu*s["G"]), det/(mu*s["A"]*s["v"])

        def refine(left, right, index):
            sign = curve(left)[index]>0
            assert (curve(right)[index]>0)!=sign
            for _ in range(38):
                y = (left+right)/2
                if (curve(y)[index]>0)==sign:
                    left = y
                else:
                    right = y
            return (left+right)/2

        grid = np.linspace(-1.5, 1.5, 81)
        signs = np.array([curve(y)[1]>0 for y in grid])
        a, d = [refine(grid[j], grid[j+1], 1) for j in np.flatnonzero(np.diff(signs))]
        assert a<0<d and signs[0] and signs[-1]
        q = [curve(y)[0] for y in (-1.5, a, d, 1.5)]
        assert q[0]<0<q[3]
        z = (q[1] if rho>=0 else -q[2])/(s["A"]*s["X"]*mu**1.5)
        ev = []
        for j, (l, r) in enumerate(((-1.5,a), (a,d), (d,1.5))):
            if q[j]*q[j+1]<0:
                y = refine(l, r, 0)
                ev.append([y, *curve(y)[2:]])
        records.append((z, np.array(ev)))
    return records


def close(a, b, tol=1e-8):
    assert np.allclose(a, b, rtol=0, atol=tol), (a, b)


def read(name, n):
    with (HERE/(name+".csv")).open(newline="") as f:
        for r in csv.DictReader(f):
            assert int(r["n"]) in (256, 512)
            if int(r["n"])==n:
                yield {k:(v if k=="test" or not v else float(v)) for k, v in r.items()}


def load(n):
    s, = read("coefficients", n)
    ref = HERE/"axis241.csv"
    with (ref if ref.exists() else OLD/"axis.csv").open() as f:
        center, = [float(r["b"]) for r in csv.DictReader(f) if r["stage"]=="star" and int(r["n"])==n]
    assert s["b"]==center
    close([s["X"], s["G"], s["C"]], [sqrt(s["A"]/s["B"]), -s["H"]*s["X"]**2,
                                    -K*s["A"]*s["X"]/s["D"]])
    parts = terms(s, -1/sqrt(3), 1)[0]/K
    close([s[k] for k in ("k_s", "k_B", "k_E", "k_D", "k_F")], parts)
    close(sum(parts), s["kappa"])
    events = iter(read("events", n))
    records = []
    for r, (p, rho, w) in zip(read("folds", n), launches(s), strict=True):
        mu = 2.**-p
        close([r["power"], r["rho"], r["b"], r["c"]], [p, rho, s["b"]+mu, s["C"]*mu**1.5*rho])
        assert r["w"]==w and -1.5<r["peak"]<0<r["low"]<1.5
        assert 0<=r["residual"]<1e-10 and r["max_v"]<-.1
        assert r["left"]<0<r["right"] and r["high"]>r["bottom"]
        close(r["Z"], r["high"] if rho>=0 else -r["bottom"])
        if rho==0:
            center = r["T"]
        assert center==r["T"]
        predicted = list(predict(s, rho, mu)) if w=="" else []
        ev = []
        for j in range(int(r["count"])):
            row = next(events)
            assert (row["power"], row["rho"], row["w"], row["rank"])==(p, r["rho"], w, j)
            measured = [row["y"], row["delay"], row["jac"]]
            close(measured, [row["x"]/(s["X"]*sqrt(mu)), (center-row["t"])/(s["G"]*mu),
                             row["J"]/(s["v"]*s["A"]*mu)])
            for l in (0, 1):
                values = [row[k+str(l)] for k in ("y", "delay", "jac")]
                if w=="":
                    close(values, predicted[j][l])
                else:
                    assert values==[""]*3
            ev.append(measured)
        records.append((r["Z"], np.array(ev)))
    assert next(events, None) is None
    return s, records


def review(s, records, details):
    k = s["kappa"]
    controls = {(0, "fold_sign"):(k, 0, k<0), (0, "omit_E"):(k-s["k_E"], k, abs(s["k_E"]/k)>.2)}
    maxima = {p:np.zeros((2, 3)) for p in (11, 13)}
    extrema = {}
    positive = {}
    for (p, rho, w), (z, ev) in zip(launches(s), records, strict=True):
        if rho>=0:
            positive[p, rho] = ev
        # Nonzero cosine reflection compares opposite launches. Only at
        # rho=0 should a single launch reproduce its own reflected roots.
        if rho<=0:
            reflected = positive[p, abs(rho)][::-1]*[-1, 1, 1]
            close(ev[:, :2], reflected[:, :2], 1e-5)
        assert np.all(np.diff(ev[:, 0])>0) and np.all(abs(ev[:, 0])<1.5)
        triple = abs(rho)<1 if w=="" else w==1.2
        assert len(ev)==(3 if triple else 1), (p, rho, w, ev)
        # v<0 so the scaled determinant reverses the sign of J.
        assert (np.sign(ev[:, 2])==([1,-1,1] if triple else [1])).all()
        if triple:
            assert min(ev[0, 1], ev[2, 1])>ev[1, 1]
            if rho:
                assert rho*(ev[2, 1]-ev[0, 1])>0
        if w!="":
            assert (z>0)==triple and z!=0, (p, rho, w, z)
            sign = 1 if rho>0 else -1
            extrema[p, sign, w] = abs(rho), z
            if w==1.2:
                x0, y0 = extrema[p, sign, .8]
                kobs = (x0-y0*(abs(rho)-x0)/(z-y0)-1)*2**p
                controls[p, f"fold_{sign}"] = kobs, k, abs(kobs/k-1)<.1
            continue
        pred = np.array(list(predict(s, rho, 2.**-p)))
        maxima[p] = np.maximum(maxima[p], abs(pred-ev[:, None, :]).max(axis=0))
        if rho==0:
            gap = ev[2, 1]-ev[1, 1]
            model = pred[2, 1, 1]-pred[1, 1, 1]
            controls[p, "gap"] = model, gap, abs(model/gap-1)<.01
    for p, errors in maxima.items():
        for key, (before, after) in zip(("y", "delay", "jac"), errors.T):
            controls[p, key] = after, before, after<before/3
    if details:
        print(f"kappa {k:.8g}, without E {k-s['k_E']:.8g}")
        for (p, key), (value, reference, ok) in sorted(controls.items()):
            print(f"{p:2} {key:10} {value: .8g}  reference {reference: .8g}  pass={int(ok)}")
    return controls


def audit(n, details):
    s, records = load(n)
    scores = review(s, records, details)
    for row in read("controls", n):
        value, ref, passed = scores.pop((row["power"], row["test"]))
        close([row["value"], row["reference"]], [value, ref])
        assert row["passed"]==int(passed)
    assert not scores
    return s, records


def compare(label, test, reference, details):
    s, rows = test
    base, original = reference
    for key in ("X", "G", "C", "kappa"):
        assert abs(s[key]/base[key]-1)<.01, key
    diff = np.zeros(3)
    for (_, measured), (_, ref) in zip(rows, original, strict=True):
        assert measured.shape==ref.shape
        diff = np.maximum(diff, abs(measured-ref).max(axis=0))
    if details:
        print(f"{label} largest scaled position, time and determinant differences {diff}")
    assert (diff<[.002, .002, .01]).all(), diff


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    finest = audit(512, args.details)
    compare("256", audit(256, args.details), finest, args.details)
    if args.replay:
        solver = load_solver()
        s = independent_scale(solver)
        runs = replay(solver, s)
        results = review(s, runs, args.details)
        reference = review(*finest, False)
        assert all(outcome[2]==reference[k][2] for k, outcome in results.items())
        compare("FD8", (s, runs), finest, args.details)
    failed = [k for k, v in review(*finest, False).items() if not v[2]]
    print(f"244  Checked {len(finest[1])} local launches per grid, missed controls {failed}")
