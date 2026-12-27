"""Independent checks of the local spectrum and nonlinear perturbation experiment."""
import csv
from itertools import product
from math import acos, cos, isclose, log, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE/(name+".csv")).open() as stream:
        yield from csv.DictReader(stream)


def close(x,y,rel=2e-8,tol=1e-10):
    assert isclose(float(x),float(y),rel_tol=rel,abs_tol=tol),(x,y)


def cases():
    yield from product([216],[16],[40],range(4),[.06])
    yield from product([162],[16],[40],range(2),[.079])
    for L,q,m in product([2508,5568],[8,16],[1,3]):
        yield L,q,5*q/2,m,.06
    yield from product([2544,4320],[16],[40],[0,3],[.06])
    for L in [216,432,864]:
        yield L,16,40,L//27,.06
    yield 6,1,1/.81,0,.06


def roots(C,g):
    # Evaluate the quadratic in complex arithmetic, without the regime split.
    rad = complex(C*C-(1-g*g))**.5
    return (C+rad)/(1+g),(C-rad)/(1+g)


def modes(row,params):
    L,q,hz,m,gamma = params
    h,d,n = 1/q,1/hz,L*q
    theta = 2*pi*m/n
    rho2 = 1+2*q*q*(cos(theta)-1)
    for tag,x in zip(("L","h","d","n","m","gamma","rho2"),(L,h,d,n,m,gamma,rho2)):
        close(row[tag],x,tol=1e-12)
    kappa = cos(theta)-2*(sin(theta)*q)**2/rho2
    assert kappa>0 and rho2>0
    close(row["kappa"],kappa)
    # Enumerate all n spatial modes. Pair the real frame coordinates by a
    # unitary change of basis that makes the off-diagonal entries real.
    phi = np.arange(n)*(2*pi/n)
    diag = 4*cos(theta)*(np.sin(phi/2)*q)**2
    block = np.empty((n,2,2))
    block[:,0,0] = diag+2*rho2
    block[:,1,1] = diag
    block[:,1,0] = block[:,0,1] = 2*q*q*sin(theta)*np.sin(phi)
    freq = np.linalg.eigvalsh(block).ravel()
    assert freq[0]==0 and np.all(freq[1:]>0) and np.all(d*d*freq<4)
    lo,hi = float(freq[1:].min()),float(freq.max())
    close(row["mu_low"],lo)
    close(row["mu_high"],hi)
    centers = [1-d*d*v/2 for v in (lo,hi)]
    C = max(map(abs,centers))
    edge = ("low","high")[np.argmax(np.abs(centers))]
    assert row["endpoint"]==edge
    close(row["C"],C)
    def radius(g):
        return max(abs(z) for c in centers for z in roots(c,g))
    # Minimize the worst of the two endpoint moduli by interval reduction.
    u,v = 0.,1.
    for _ in range(92):
        x,y = (2*u+v)/3,(u+2*v)/3
        if radius(x)<radius(y):
            v = y
        else:
            u = x
    opt = float(row["optimum"])
    low_only = float(row["low_only"])
    close(opt,(u+v)/d,2e-6)
    close(low_only,2*sin(acos(centers[0]))/d,2e-6)
    close(row["ratio_gamma"],opt*L/(4*pi))
    g = (u+v)/2
    assert radius(.995*g)>radius(g) and radius(min(1.,1.005*g))>radius(g)
    R = radius(gamma*d/2)
    # At the minimum the two controlling roots coincide. Their product
    # avoids cancellation in a numerically near-zero discriminant.
    target = sqrt((1-g)/(1+g))
    close(row["R"],R)
    close(row["R_opt"],target)
    close(row["tau"],-d/log(R),2e-6)
    close(row["tau_opt"],-d/log(target),3e-6)
    close(row["ratio_tau"],float(row["tau"])*(2*pi/L)**2/gamma)
    close(row["ratio_tau_opt"],float(row["tau_opt"])*2*pi/L)
    if edge=="high":
        assert radius(low_only*d/2)>target
    return C,lo


def scalar(C,g,t):
    # Closed forms for equal starting layers at times -1 and 0.
    if abs(1-C*C-g*g)<1e-15:
        z = C/(1+g)
        return (1+t*(1-z))*z**t
    z,w = roots(C,g)
    # y(t)=u z^t+v w^t, y(-1)=y(0)=1.
    u = z*(1-w)/(z-w)
    y = u*z**t+(1-u)*w**t
    assert abs(y.imag)<1e-8
    return y.real


def control(mode,obs):
    m = int(obs["m"])
    C = float(mode["C"])
    critical = float(mode["optimum"])
    gamma = float(obs["cancel"])
    J = round(pi/acos(C)-.5)
    assert (m,J)==(int(mode["m"]),int(obs["J"])) and 0<gamma<critical
    close(obs["critical"],critical)
    R = max(abs(z) for z in roots(C,gamma/80))
    close(obs["R_cancel"],R)
    assert R>float(mode["R_opt"])
    for tag,a,j in (("undamped",0,J),("critical_value",critical,J),
                    ("cancel_value",gamma,J),("next_value",gamma,J+1)):
        close(obs[tag],scalar(C,a/80,j),tol=2e-8)
    assert float(obs["undamped"])<0<float(obs["critical_value"])
    assert abs(float(obs["cancel_value"]))<1e-8 and abs(float(obs["next_value"]))>1e-6
    return J,critical,gamma


def trace(mode,mu,J,label,gamma,epsilon,lines):
    n,m = int(mode["n"]),int(mode["m"])
    theta = 2*pi*m/n
    r = sqrt(1-1024*sin(theta/2)**2)
    t = np.arange(n)*2*pi/n
    # Use the other row of the eigenvalue equation for the initial ratio.
    C = float(mode["C"])
    off = 512*sin(theta)*sin(2*pi/n)
    ratio = (1024*sin(pi/n)**2*cos(theta)-mu)/off if m else 0.
    f = ratio*np.sin(t)+1j*np.cos(t)
    sq = np.mean(abs(f)**2)
    state = r+np.array([[epsilon],[-epsilon]])*f
    old = state.copy()
    g = gamma/80
    # Integrate in the rotated frame, including the phase in the neighbor coupling.
    phase = np.exp(1j*theta)
    lag = .16*phase.conjugate()
    lead = .16*phase
    times = {0,1,J,J+1,*(round(a*40*float(mode["tau_opt"])) for a in (1,2,4,8))}
    errors = []
    for j in range(max(times)+1):
        if j in times:
            row = next(lines)
            assert (int(row["m"]),row["setting"],float(row["epsilon"]),int(row["tick"]))==(
                m,label,epsilon,j)
            close(row["gamma"],gamma)
            y = scalar(C,g,j)
            delta = (state[0]-state[1])/(2*epsilon)
            value = np.mean((delta*f.conj()).real)/sq
            error = sqrt(np.mean(abs(delta-y*f)**2)/sq)
            close(row["linear"],y,tol=3e-8)
            close(row["measured"],value,tol=5e-7)
            close(row["residual"],error,tol=5e-7)
            for name,w in zip(("plus","minus"),state):
                angle = np.angle(phase*np.roll(w,-1)/w)
                close(int(row["winding_"+name]),angle.sum()/(2*pi))
                close(row["minimum_"+name],abs(w).min(),tol=1e-8)
            errors.append(float(row["residual"]))
        if j<max(times):
            neighbors = lead*np.roll(state,-1,axis=1)+lag*np.roll(state,1,axis=1)
            mass = 1.68+(1-state.real**2-state.imag**2)/1600
            old,state = state,(neighbors+mass*state+(g-1)*old)/(1+g)
    return max(errors)


def verify(details=False):
    rows = list(read("modes"))
    extrema = [modes(row,params) for row,params in zip(rows,cases(),strict=True)]
    results = dict(
        coincidence=all(abs(float(r["optimum"])/.06-1)<.04 for r in rows[:2]),
        slow=all(float(r["tau"])>9000 and abs(float(r["ratio_gamma"])-1)<.001
                 for r in rows if int(r["L"])>=2500),
        density=all(float(r["ratio_gamma"])<.95 for r in rows if int(r["m"])>=8),
        high=rows[-1]["endpoint"]=="high")
    data = list(read("trajectories"))
    lines = iter(data)
    high = 0.
    cancellation = True
    for m,obs in enumerate(read("controls")):
        assert int(obs["m"])==m
        J,opt,cancel = control(rows[m],obs)
        for label,gamma in (("light",.054),("critical",opt),("reference",.06),("single",cancel)):
            for eps in (.001,.0001):
                error = trace(rows[m],extrema[m][1],J,label,gamma,eps,lines)
                high = max(high,error)
                if details:
                    print("131",m,label,eps,"max residual",error,flush=True)
        for eps in (.001,.0001):
            values = {r["setting"]:abs(float(r["measured"])) for r in data
                      if (int(r["m"]),int(r["tick"]),float(r["epsilon"]))==(m,J,eps)}
            cancellation &= values["single"]<values["critical"]
    assert m==1 and next(lines,None) is None
    results["single_snapshot"] = cancellation
    results["field"] = high<.0001
    print("131 checked",len(rows),"spectra and",len(data),"paired snapshots.",results)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    verify("--details" in sys.argv)
