"""Check the 241 tables and optionally replay using a different wave solver."""
import argparse
import csv
from math import isclose, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial


HERE = Path(__file__).resolve().parent
N, RATE, L = 512, 128, 8*pi
H, DT = L/N, 1/RATE
ANGLE = np.arange(N)*(2*pi/N)


def laplacian(u):
    block = np.concatenate((u[-4:], u, u[:4]))
    out = (-205/72)*u
    for j, factor in enumerate((8/5, -1/5, 8/315, -1/560), 1):
        out += factor*(block[4-j:N+4-j] + block[4+j:N+4+j])
    return out/H**2


def evolve(b, c=0., c2=0., end=6):
    """Fourth order wave recurrence after removing the damping."""
    p = 2*np.sin(ANGLE)+b*np.sin(2*ANGLE)+c*np.cos(ANGLE)+c2*np.cos(2*ANGLE)
    z = np.empty((end*RATE+1, N), complex)
    decay = np.exp(-np.arange(len(z))*DT/4)
    z[0] = 1
    v = .25+1j*p
    # z''(0)=1/16, z'''(0)=v_xx+v/16 and z''''(0)=1/256-2p².
    z[1] = 1+DT*v+DT**2/32+DT**3/6*(laplacian(v)+v/16)+DT**4/24*(1/256-2*p*p)
    for i in range(1, len(z)-1):
        u = z[i]
        k = decay[i]**2
        r = abs(u)**2
        f = 17/16-k*r
        a = laplacian(u)+f*u
        v = (u-z[i-1])/DT+DT*a/2
        dr = 2*(u.conj()*v).real
        ddr = 2*((u.conj()*a).real+abs(v)**2)
        ftt = f*a-k*((2*dr-r)*v+(ddr-dr+.25*r)*u)
        z[i+1] = 2*u-z[i-1]+DT**2*a+DT**4/12*(laplacian(a)+ftt)
    z *= decay[:, None]
    return z


# Nine nodes about a nearest sample. Construct cardinal functions from roots.
SITES = np.arange(-4, 5)
P = [Polynomial.fromroots(SITES[SITES!=j]) for j in SITES]
W = [np.stack([(p/p(j)).deriv(d).coef for p, j in zip(P, SITES)]) for d in range(4)]


def basis(x, derivative=0):
    return np.polynomial.polynomial.polyval(x, W[derivative].T).T


def at(u, t, x=0., higher=False):
    i, j = round(t/DT), round(x/H)
    z = u[(i+SITES)[:, None], (j+SITES)%N]
    a, b = t/DT-i, x/H-j
    val, speed = basis(a)@z, basis(a, 1)@z/DT
    point = val@basis(b), speed@basis(b), val@basis(b, 1)/H
    if higher:
        return (*point, val@basis(b, 2)/H**2, val@basis(b, 3)/H**3, speed@basis(b, 1)/H)
    return point


def axis(b, u=None):
    if u is None:
        u = evolve(b)
    a = u[3*RATE:11*RATE//2+1, 0].real
    (i,) = np.where((a[:-1]>0) & (a[1:]<=0))[0]
    lo = 3+i*DT
    hi = lo+DT
    for _ in range(40):
        t = (lo+hi)/2
        if at(u, t)[0].real>0:
            lo = t
        else:
            hi = t
    _, v, w, k, m, r = at(u, t, higher=True)
    bend = -.5*k.real/v.real
    return dict(t=t, v=v.real, s=w.imag, H=bend, B=m.imag/6+bend*r.imag, mixed=bend*r.imag)


def calibration():
    base = [axis(1+k/32) for k in range(9)]
    assert all(l["s"]>r["s"] and l["t"]>r["t"] for l, r in zip(base, base[1:]))
    lo, hi = 1., 1.25
    for _ in range(29):
        b = (lo+hi)/2
        if axis(b)["s"]>0:
            lo = b
        else:
            hi = b
    b = (lo+hi)/2
    scale = axis(b)
    scale["b"] = b

    def response(c, d=0.):
        return at(evolve(b, c, d), scale["t"])[0].imag

    for e in (1/1024, 1/4096):
        a = (axis(b-e)["s"]-axis(b+e)["s"])/(2*e)
        d = (response(e)-response(-e))/(2*e)
        if "A" in scale:
            assert abs(scale["A"]/a-1)<.002 and abs(scale["D"]/d-1)<.002
        scale.update(A=a, D=d)
    d2 = (response(0, e)-response(0, -e))/(2*e)
    assert abs(d+b*d2-2*scale["s"])<1e-5
    x = sqrt(a/scale["B"])
    scale.update(X=x, G=-scale["H"]*x*x, C=2*a*x/(3*sqrt(3)*abs(d)))
    return scale


def graph_seeds(data, x, dx, periodic):
    """Follow real zero curves in either time direction along x."""
    i, j = np.where((data[1:].real>0)!=(data[:-1].real>0))
    inside = (i>=4) & (i<len(data)-5)
    i, j = i[inside], j[inside]
    patch = data[i[:, None]+SITES, j[:, None]]
    r = np.full(len(i), .5)
    for _ in range(5):
        r -= (basis(r)*patch.real).sum(1)/(basis(r, 1)*patch.real).sum(1)
    re = (basis(r)*patch.real).sum(1)
    good = np.isfinite(r) & (abs(re)<1e-9) & (r>=-1e-6) & (r<=1.000001)
    q = (basis(r)*patch.imag).sum(1)
    t = (i+r)*DT
    for a in np.flatnonzero(good):
        neighbor = j[a]+1
        if periodic:
            neighbor %= len(x)
        for b in np.flatnonzero(good & (j==neighbor) & (abs(t-t[a])<.25) & (q*q[a]<=0)):
            yield (t[a]+t[b])/2, x[j[a]]+dx/2


def locate(u, zoom):
    starts = list(graph_seeds(u, ANGLE*4, H, True))
    if zoom:
        x = np.arange(-200, 201)/384
        j = np.rint(x/H).astype(int)
        w = basis(x/H-j)
        values = np.einsum("aj,taj->ta", w, u[:6*RATE, (j[:, None]+SITES)%N])
        starts.extend(graph_seeds(values, x, 1/384, False))
    found = []
    for t, x in starts:
        for _ in range(24):
            if not 4*DT<t<13-4*DT:
                break
            x = (x+L/2)%L-L/2
            y, v, w = at(u, t, x)
            jac = np.array([[v.real, w.real], [v.imag, w.imag]])
            dt, dx = np.linalg.solve(jac, [y.real, y.imag])
            if abs(y)<1e-10 and max(abs(dt), abs(dx))<1e-10:
                if not any(abs(p-x)<1e-6 and abs(h-t)<1e-6 for p, h, _ in found):
                    found.append((x, t, np.linalg.det(jac)))
                break
            t -= dt
            x -= dx
    return sorted(found)


def count(u):
    """Count signed crossings of the positive real ray."""
    w = np.roll(u, -1, axis=-1)
    a, b = u.imag>0, w.imag>0
    side = (u.conj()*w).imag
    return ((~a & b & (side>0)).sum(axis=-1) - (a & ~b & (side<0)).sum(axis=-1))


def middle(u, t):
    i = round(t/DT)
    line = basis(t/DT-i)@u[i+SITES]
    freq = np.fft.fft(line, norm="forward")
    padded = np.zeros(131072, complex)
    padded[:N//2+1], padded[-N//2:] = freq[:N//2+1], freq[N//2:]
    padded[[N//2, -N//2]] /= 2
    dense = np.fft.ifft(padded, norm="forward")
    assert count(dense)==count(dense[::2])
    return count(dense)


def inputs(s):
    for j in range(9):
        yield 1+j/32, 0., 0, 0.
    for c in (-.25, .25):
        yield 1.25, c, 0, 0.
    for p in (8, 10, 12):
        mu = 2.**-p
        yield s["b"]-mu, 0., -p, 0.
        levels = [.125, .5, 1.25]
        if p==12:
            levels.extend([.9, 1.1])
        for rho in [0.]+[v for r in levels for v in (r, -r)]:
            yield s["b"]+mu, s["C"]*mu**1.5*rho, p, rho


def predicted(rho):
    if abs(rho)<1:
        return sorted(2*np.cos((np.arccos(rho)+j*2*pi)/3)/sqrt(3) for j in range(3))
    return [np.sign(rho)*2*np.cosh(np.arccosh(abs(rho))/3)/sqrt(3)]


def plateaus(e, c):
    if len(e)==1:
        return []
    left, center, right = [a[1] for a in e]
    if c:
        return [(left+right)/2, (max(left, right)+center)/2]
    return [(left+right+2*center)/4]


def replay(s):
    events, native = [], 0
    minimum = float("inf")
    for b, c, p, rho in inputs(s):
        u = evolve(b, c, end=13)
        ev = locate(u, p!=0)
        assert len(ev) in (1, 3), (b, c, ev)
        times = plateaus(ev, c)
        assert [middle(u, t) for t in times]==[-1, -2][2-len(times):], (b, c, ev)
        ticks = count(u)
        assert ticks[0]==0 and ticks[-1]==-1
        native += int(np.count_nonzero(np.diff(ticks))<len(times)+1)
        m = min(abs(u[:321]).min(), abs(u[768:]).min(),
                abs(u[:, np.minimum(ANGLE, 2*pi-ANGLE)>=.5]).min())
        minimum = min(m, minimum)
        events.append(ev)
        del u
    assert minimum>.001 and native>0
    print(f"FD8 minimum outside window {minimum:.8g}, missed plateaus in {native} runs")
    return events


def close(a, b, tol=1e-10):
    assert isclose(a, b, abs_tol=tol, rel_tol=0), (a, b, tol)


def inspect(s, events, rec=None):
    """Rebuild the forecasts on each numerical dataset."""
    assert min(s["A"], s["B"], -s["H"], -s["D"], -s["v"])>0
    assert abs(s["mixed"]/s["B"])>.10
    errors = np.zeros(3)
    summary = {}
    reflections = {}
    for i, ((b, c, p, rho), ev) in enumerate(zip(inputs(s), events, strict=True)):
        triple = b>s["b"] and abs(rho)<1
        assert len(ev)==(3 if triple else 1), (i, b, c, ev)
        assert all(-2<x<2 and 2.5<t<6 for x, t, _ in ev)
        assert ev==sorted(ev)
        assert [np.sign(a[2]) for a in ev]==([-1, 1, -1] if triple else [-1])
        if c>=0:
            reflections[b, c] = ev
        if triple:
            left, mid, right = ev
            assert max(left[1], right[1])<mid[1]
            if c:
                assert c*(left[1]-right[1])>0
        if i==0:
            close(ev[0][1], 4.8707084491, .0000100001)
        if i==8:
            assert 3.94000<left[1]<3.94020 and 3.94000<right[1]<3.94020
            assert 4.22028<mid[1]<4.22036
        if i in (9, 10):
            t, u, v = sorted(r[1] for r in ev)
            assert 3.8125<t<3.90625 and 4.046875<u<4.125 and 4.171875<v<4.25
        if p<=0:
            continue
        mu = 2.**-p
        if rho==0:
            center = mid[1]
        for j, ((x, t, jac), root) in enumerate(zip(ev, predicted(rho), strict=True)):
            vals = np.array([x/(s["X"]*sqrt(mu)), (center-t)/(s["G"]*mu), jac/(s["v"]*s["A"]*mu)])
            err = abs(vals-np.array([root, root**2, 3*root**2-1]))
            if rec is not None:
                row = rec[i, j]
                close(row["root"], root)
                for name, value in zip(("y", "delay", "jac"), vals):
                    close(row[name], value, 5e-8)
            if p>=10:
                errors = np.maximum(errors, err)
        if p==12 and rho==0:
            summary["symmetric_position"] = err[0]
            summary["symmetric_gap"] = err[1]
        if p==12 and abs(rho)==.125:
            summary[f"split_{rho}"] = abs(left[1]-right[1])*sqrt(mu)/abs(c)
    for (b, c, _, _), ev in zip(inputs(s), events):
        if c<=0:
            for (x, t, j), (r, u, k) in zip(ev, reversed(reflections[b, -c]), strict=True):
                close(x, -r, 1e-5)
                close(t, u, 1e-5)
                assert j*k>0
    summary.update(zip(("error_position", "error_delay", "error_jacobian"), errors))
    return summary


def records(table, n):
    text = {"stage", "native", "w16", "w17", "test", "source"}
    with (HERE/(table+".csv")).open(newline="") as f:
        for row in csv.DictReader(f):
            assert int(row["n"]) in (256, 512)
            if int(row["n"])==n:
                yield {k:v if k in text or v=="" else float(v) for k, v in row.items()}


def ledger(n):
    rows = list(records("axis", n))
    curve, steps, star, sides = rows[:9], rows[9:35], rows[35], rows[36:]
    assert len(rows)==40 and star["stage"]=="star"
    assert all(3<r["t"]<5.5 and r["v"]<0 for r in rows)
    assert [r["b"] for r in curve]==[1+j/32 for j in range(9)]
    assert all(r["stage"]=="base" and r["index"]==i for i, r in enumerate(curve))
    ctr = list(records("controls", n))
    s = {r["test"]:r["value"] for r in ctr}
    assert len(ctr)==len(s)
    s.update({k:star[k] for k in ("b", "t", "mixed")})
    for k in ("t", "s"):
        m = min(a[k]-b[k] for a, b in zip(curve, curve[1:]))
        assert m>0
        close(m, s["minimum_drop_"+k])
    lo = max(r["b"] for r in curve if r["s"]>0)
    hi = min(r["b"] for r in curve if r["s"]<0)
    for j, r in enumerate(steps):
        assert r["stage"]=="bisect" and r["index"]==j and r["b"]==(lo+hi)/2
        if r["s"]>0:
            lo = r["b"]
        else:
            hi = r["b"]
    assert star["b"]==(lo+hi)/2
    for k in ("H", "v"):
        close(s[k], star[k])
    close(s["B"], star["frozen"]+star["mixed"])
    close(s["omitted_fraction"], abs(star["mixed"]/s["B"]))
    for p, a, b in ((10, *sides[:2]), (12, *sides[2:])):
        delta = 2.**-p
        assert a["b"]==s["b"]-delta and b["b"]==s["b"]+delta
        close(s["A10" if p==10 else "A"], (a["s"]-b["s"])/(2*delta))
    for k in ("A", "D"):
        close(s["increment_"+k], abs(s[k+"10"]/s[k]-1))
        assert s["increment_"+k]<.002
    close(s["translation"], abs(s["D"]+s["b"]*s["D2"]-2*star["s"]))
    assert s["translation"]<1e-5
    close(s["X"], sqrt(s["A"]/s["B"]))
    close(s["X_frozen"], sqrt(s["A"]/star["frozen"]))
    close(s["C"], 2*s["A"]*s["X"]/(3*sqrt(3)*abs(s["D"])))
    close(s["G"], -s["H"]*s["X"]**2)
    close(s["sensitivity"], 2*abs(s["H"]*s["D"])*s["X"]/s["A"])
    scans = list(records("scans", n))
    roots = list(records("events", n))
    rec = {(e["case"], e["rank"]):e for e in roots}
    events = []
    missed = 0
    assert len(roots)==len(rec)==sum(r["count"] for r in scans)
    assert all(0<=r["residual"]<1e-10 and r["source"] in ("mesh", "zoom", "mesh+zoom") for r in roots)
    for i, (settings, r) in enumerate(zip(inputs(s), scans, strict=True)):
        assert r["case"]==i and r["terminal"]==-1 and r["remote_min"]>.001
        for k, z in zip(("b", "c", "power", "rho"), settings):
            close(r[k], z)
        assert r["mesh"]+r["zoom"]>=r["failed"]+r["count"]
        ev = [tuple(rec[i, j][k] for k in ("x", "t", "J")) for j in range(int(r["count"]))]
        events.append(ev)
        if i<=8:
            close(curve[i]["t"], ev[len(ev)//2][1], 1e-8)
            close(curve[i]["s"]*curve[i]["v"], ev[len(ev)//2][2], 1e-8)
        samples = plateaus(ev, r["c"])
        assert r["w17"]==r["w16"]==("", "-2", "-1|-2")[len(samples)]
        ticks = [int(v) for v in r["native"].split("|")]
        assert ticks[0]==0 and ticks[-1]==-1 and all(a!=b for a, b in zip(ticks, ticks[1:]))
        missed += len(ticks)<2+len(samples)
    assert missed==s["native_misses"] and missed>0
    for name, metric in inspect(s, events, rec).items():
        close(s[name], metric, 5e-8)
    assert {r["test"] for r in ctr if r["passed"]==0}==misses(s)
    return s, events


def misses(s):
    errors = {"error_position":.06, "error_delay":.1, "error_jacobian":.25,
              "symmetric_position":.02, "symmetric_gap":.02}
    failed = {k for k, lim in errors.items() if s[k]>=lim}
    for k in ("split_0.125", "split_-0.125"):
        sensitivity = 2*abs(s["H"]*s["D"])*s["X"]/s["A"]
        if abs(s[k]/sensitivity-1)>=.05:
            failed.add(k)
    return failed


def compare(name, s, events, ref, saved, details):
    close(s["b"], ref["b"], 2e-5)
    close(s["t"], ref["t"], 1e-4)
    for key in ("v", "H", "B", "D", "A", "X", "C", "G"):
        assert abs(s[key]/ref[key]-1)<.01, (key, s[key], ref[key])
    assert misses(s)==misses(ref)=={"symmetric_gap", "error_position", "error_delay", "error_jacobian"}
    diff = np.zeros(2)
    for a, b in zip(events, saved, strict=True):
        for u, v in zip(a, b, strict=True):
            assert u[2]*v[2]>0
            diff = np.maximum(diff, abs(np.subtract(u[:2], v[:2])))
    assert max(diff)<.001
    if details:
        print(f"{name} b*={s['b']:.11f}, T={s['t']:.11f}, max dx={diff[0]:.4g}, dt={diff[1]:.4g}")
        for k in sorted(misses(s)):
            print(f"  {k} {s[k]:.8g}")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O to enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--details", action="store_true")
    options = parser.parse_args()
    ref, saved = ledger(512)
    compare("Fourier 256", *ledger(256), ref, saved, options.details)
    if options.replay:
        s = calibration()
        events = replay(s)
        s.update(inspect(s, events))
        compare("FD8", s, events, ref, saved, options.details)
    print("241  Checked 39 launches per grid and retained four missed magnitude forecasts")
