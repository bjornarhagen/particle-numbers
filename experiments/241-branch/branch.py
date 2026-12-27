"""Numerical test of a pitchfork and its unfolding. See PLAN.md."""
import csv
from math import floor, pi, sqrt

import numpy as np


L = 8*pi
AXIS, EVENTS, SCANS, CONTROLS = [], [], [], []


def save(name, records):
    with open(name+".csv", "w", newline="") as f:
        writer = csv.DictWriter(f, records[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def basis(m):
    """Columns of the inverse Vandermonde matrix are the Lagrange polynomials."""
    nodes = np.arange(1-m//2, 1+m//2)
    return nodes, np.linalg.inv(np.vander(nodes, increasing=True))


X, LX = basis(10)
T, LT = basis(6)


def weights(poly, z, order=0):
    for _ in range(order):
        poly = poly[1:] * np.arange(1, len(poly))[:, None]
    return (np.asarray(z)[..., None] ** np.arange(len(poly))) @ poly


def det(v, w):
    return v.real*w.imag-v.imag*w.real


def winding(u):
    return np.rint(np.angle(u.conj()*np.roll(u, -1, axis=-1)).sum(axis=-1)/(2*pi)).astype(int)


class Fourier:
    def __init__(self, n):
        self.n, self.rate, self.dx = n, n//4, L/n
        self.theta = 2*pi*np.fft.fftfreq(n)
        self.lap = -(np.fft.fftfreq(n)*n/4)**2

    def wave(self, b, c=0., c2=0., end=6):
        theta = self.theta
        v = 1j*(2*np.sin(theta)+b*np.sin(2*theta)+c*np.cos(theta)+c2*np.cos(2*theta))
        U = np.empty((self.rate*end+1, self.n), complex)
        U[0] = 1
        h = 1/self.rate

        def force(u, v):
            return np.fft.ifft(self.lap*np.fft.fft(u)) + (1-abs(u)**2)*u - v/2

        for i, u in enumerate(U[:-1]):
            a = force(u, v)
            p = v+(h/2)*a
            g = force(u+(h/2)*v, p)
            q = v+(h/2)*g
            k = force(u+(h/2)*p, q)
            r = v+h*k
            w = force(u+h*q, r)
            U[i+1] = u+(h/6)*(v+2*p+2*q+r)
            v = v+(h/6)*(a+2*g+2*k+w)
        return U

    def local(self, U, t, x, high=False):
        a, b = t*self.rate, x/self.dx
        i = min(max(floor(a), 2), len(U)-4)
        j = floor(b)
        region = U[np.ix_(i+T, (j+X)%self.n)]
        u = weights(LT, a-i) @ region
        v = (self.rate*weights(LT, a-i, 1)) @ region
        w = weights(LX, b-j)
        d = weights(LX, b-j, 1)/self.dx
        ans = u@w, v@w, u@d
        if high:
            return (*ans, u@weights(LX, b-j, 2)/self.dx**2,
                    u@weights(LX, b-j, 3)/self.dx**3, v@d)
        return ans

    def descending(self, cols):
        """Interpolate downcrossings of R in a collection of time series."""
        start = 3*self.rate
        y = cols[start:11*self.rate//2+1].real
        i, j = np.nonzero((y[:-1]>0) & (y[1:]<=0))
        i += start
        patch = cols[i[:, None]+T, j[:, None]]
        f = np.full(len(i), .5)
        for _ in range(5):
            f -= (weights(LT, f)*patch.real).sum(1)/(weights(LT, f, 1)*patch.real).sum(1)
        return (i+f)/self.rate, j, (weights(LT, f)*patch.imag).sum(1)

    def axis(self, b, stage, index):
        U = self.wave(b)
        times, _, _ = self.descending(U[:, :1])
        if len(times) != 1:
            raise ValueError(f"ambiguous descending root at b={b}: {times}")
        t = times[0]
        _, v, w, r, y, z = self.local(U, t, 0, True)
        H = -r.real/(2*v.real)
        AXIS.append(dict(n=self.n, stage=stage, index=index, b=b, t=t, v=v.real,
                         s=w.imag, H=H, frozen=y.imag/6, mixed=H*z.imag))
        return AXIS[-1]

    def calibrate(self):
        def value(name, observed, passed=""):
            CONTROLS.append(dict(n=self.n, test=name, value=observed,
                                 passed=int(passed) if passed != "" else ""))

        base = [self.axis(1+j/32, "base", j) for j in range(9)]
        for k in ("t", "s"):
            m = min(a[k]-b[k] for a, b in zip(base, base[1:]))
            value("minimum_drop_"+k, m, m>0)
        changes = [(a["b"], b["b"]) for a, b in zip(base, base[1:]) if a["s"]>0>b["s"]]
        if len(changes) != 1:
            raise ValueError(f"unresolved change of slope: {base}")
        lo, hi = changes[0]
        for j in range(26):
            mid = (lo+hi)/2
            if self.axis(mid, "bisect", j)["s"]>0:
                lo = mid
            else:
                hi = mid
        b = (lo+hi)/2
        star = self.axis(b, "star", 0)
        t, H, v = (star[k] for k in ("t", "H", "v"))
        B = star["frozen"]+star["mixed"]

        def response(c, d=0.):
            return self.local(self.wave(b, c, d), t, 0)[0].imag

        for power in (10, 12):
            e = 2.**-power
            sm = self.axis(b-e, "delta", -power)["s"]
            sp = self.axis(b+e, "delta", power)["s"]
            A = (sm-sp)/(2*e)
            D = (response(e)-response(-e))/(2*e)
            if power == 10:
                a0, d0 = A, D
                value("A10", A)
                value("D10", D)
        d2 = (response(0, e)-response(0, -e))/(2*e)
        value("D2", d2)
        err = abs(D+b*d2-2*star["s"])
        value("translation", err, err<1e-5)
        for k, z in (("A", a0/A), ("D", d0/D)):
            value("increment_"+k, abs(z-1), abs(z-1)<.002)
        for k, z, sign in (("A", A, 1), ("B", B, 1), ("D", D, -1), ("H", H, -1), ("v", v, -1)):
            value(k, z, sign*z>0)
        value("omitted_fraction", abs(star["mixed"]/B), abs(star["mixed"]/B)>.1)
        if star["frozen"]>0:
            value("X_frozen", sqrt(A/star["frozen"]))
        scale = sqrt(A/B)
        G = -H*scale**2
        C = 2*A*scale/(3*sqrt(3)*abs(D))
        for k, z in (("X", scale), ("G", G), ("C", C), ("sensitivity", 2*abs(H)*scale*abs(D)/A)):
            value(k, z)
        return b, t, v, A, D, scale, G, C

    def cells(self, U):
        def spans(a):
            hi = np.maximum(a[:-1], a[1:])
            lo = np.minimum(a[:-1], a[1:])
            return ((np.maximum(hi, np.roll(hi, -1, 1))>=0) &
                    (np.minimum(lo, np.roll(lo, -1, 1))<=0))

        i, j = np.nonzero(spans(U.real) & spans(U.imag))
        return list(zip((i+.5)/self.rate, (j+.5)*self.dx))

    def zoom(self, U):
        x = (np.arange(-128, 128)+.5)/256
        j = np.floor(x/self.dx).astype(int)
        # Interpolate in space before following the descending real zero graph.
        w = weights(LX, x/self.dx-j)
        cols = np.einsum("tjk,jk->tj", U[:6*self.rate, (j[:, None]+X)%self.n], w)
        ts, js, qs = self.descending(cols)
        seeds = []
        for i, j, q in zip(ts, js, qs):
            other = (js==j+1) & (abs(ts-i)<.125) & (qs*q<=0)
            for t in ts[other]:
                seeds.append(((i+t)/2, x[j]+1/512))
        return seeds

    def solve(self, U, t, x):
        for _ in range(25):
            if not 0<=t<=13 or not np.isfinite(x):
                break
            x = (x+L/2)%L-L/2
            u, v, w = self.local(U, t, x)
            J = det(v, w)
            if J == 0:
                break
            dt, dx = det(u, w)/J, det(v, u)/J
            if abs(u)<1e-10 and max(abs(dt), abs(dx))<1e-10:
                return t, x, J, abs(u)
            t, x = t-dt, x-dx

    def events(self, U, zoom):
        roots = []
        raw = self.cells(U)
        fine = self.zoom(U) if zoom else []
        failures = 0
        for source, seeds in (("mesh", raw), ("zoom", fine)):
            for t0, x0 in seeds:
                found = self.solve(U, t0, x0)
                if found is None:
                    failures += 1
                    continue
                t, x, J, res = found
                for r in roots:
                    if abs(r[0]-t)<1e-6 and abs((r[1]-x+L/2)%L-L/2)<1e-6:
                        if source not in r[-1]:
                            r[-1] += "+"+source
                        break
                else:
                    roots.append([t, x, J, res, source])
        return sorted(roots, key=lambda r:r[1]), len(raw), len(fine), failures

    def plateau(self, U, t):
        a = t*self.rate
        i = floor(a)
        f = weights(LT, a-i) @ U[i+T]
        fourier = np.fft.fft(f)/self.n
        k = self.n//2
        dense = np.zeros(2**17, complex)
        dense[:k], dense[-k+1:] = fourier[:k], fourier[-k+1:]
        dense[k] = dense[-k] = fourier[k]/2
        y = np.fft.ifft(dense, norm="forward")
        return winding(y[::2]), winding(y)

    def scan(self):
        b0, _, v, A, D, scale, G, C = self.calibrate()
        cases = [(1+j/32, 0., 0, 0.) for j in range(9)]
        cases += [(1.25, c, 0, 0.) for c in (-.25, .25)]
        for p in (8, 10, 12):
            mu = 2.**-p
            cases.append((b0-mu, 0., -p, 0.))
            for rho in (0., .125, -.125, .5, -.5, 1.25, -1.25, *((.9, -.9, 1.1, -1.1) if p==12 else ())):
                cases.append((b0+mu, rho*C*mu**1.5, p, rho))
        for index, (b, c, p, rho) in enumerate(cases):
            U = self.wave(b, c, end=13)
            roots, raw, refined, missed = self.events(U, p!=0)
            ticks = winding(U)
            trace = ticks[np.r_[True, np.diff(ticks)!=0]]
            outside = abs(4*self.theta)>=2
            radius = min(abs(U[:, outside]).min(), abs(U[:5*self.rate//2+1]).min(),
                         abs(U[6*self.rate:]).min())
            times = sorted(t for t, *_ in roots)
            if c==0 and len(roots)==3:
                times = sorted([(roots[0][0]+roots[2][0])/2, roots[1][0]])
            readouts = [self.plateau(U, (a+d)/2) for a, d in zip(times, times[1:])]
            SCANS.append(dict(n=self.n, case=index, b=b, c=c, power=p, rho=rho,
                              mesh=raw, zoom=refined, failed=missed, count=len(roots),
                              remote_min=radius, terminal=ticks[-1],
                              native="|".join(map(str, trace)),
                              w16="|".join(str(pair[0]) for pair in readouts),
                              w17="|".join(str(pair[1]) for pair in readouts)))
            if p>0:
                mu = b-b0
                if c==0:
                    center = self.descending(U[:, :1])[0][0]
                poly = np.roots([1, 0, -1, np.sign(D)*2*rho/(3*sqrt(3))])
                targets = sorted(z.real for z in poly if abs(z.imag)<1e-9)
            for j, (t, x, J, res, source) in enumerate(roots):
                target = y = delay = jac = ""
                if p>0:
                    y = x/(scale*sqrt(mu))
                    delay = (center-t)/(G*mu)
                    jac = J/(v*A*mu)
                    if len(targets)==len(roots):
                        target = targets[j]
                EVENTS.append(dict(n=self.n, case=index, rank=j, t=t, x=x, J=J,
                                   residual=res, source=source, root=target,
                                   y=y, delay=delay, jac=jac))
            del U
        self.summary()

    def summary(self):
        scans = [s for s in SCANS if s["n"]==self.n]
        events = [[r for r in EVENTS if r["n"]==self.n and r["case"]==s["case"]] for s in scans]
        controls = {r["test"]:r["value"] for r in CONTROLS if r["n"]==self.n}
        scaled = [r for s, ev in zip(scans, events) if s["power"]>=10 for r in ev if r["root"]!=""]
        if scaled:
            for label, rule, tol in (("position", lambda z:z, .06), ("delay", lambda z:z**2, .10),
                                     ("jacobian", lambda z:3*z**2-1, .25)):
                key = {"position":"y", "delay":"delay", "jacobian":"jac"}[label]
                e = max(abs(r[key]-rule(r["root"])) for r in scaled)
                CONTROLS.append(dict(n=self.n, test="error_"+label, value=e, passed=int(e<tol)))
        for s, ev in zip(scans, events):
            if s["power"]==12 and len(ev)==3:
                if s["rho"]==0:
                    for label, e in (("position", ev[2]["y"]-1), ("gap", ev[2]["delay"]-ev[1]["delay"]-1)):
                        CONTROLS.append(dict(n=self.n, test="symmetric_"+label, value=abs(e), passed=int(abs(e)<.02)))
                elif abs(s["rho"])==.125:
                    measured = abs(ev[0]["t"]-ev[2]["t"])/64/abs(s["c"])
                    error = abs(measured/controls["sensitivity"]-1)
                    CONTROLS.append(dict(n=self.n, test=f"split_{s['rho']}", value=measured,
                                         passed=int(error<.05)))
        missed = sum(len(s["native"].split("|"))<2+len(s["w17"].split("|")) for s in scans if s["w17"])
        CONTROLS.append(dict(n=self.n, test="native_misses", value=missed, passed=int(missed>0)))


if __name__ == "__main__":
    for sites in (256, 512):
        Fourier(sites).scan()
        print(f"Finished {sites} sites", flush=True)
    for name, records in (("axis", AXIS), ("scans", SCANS), ("events", EVENTS), ("controls", CONTROLS)):
        save(name, records)
