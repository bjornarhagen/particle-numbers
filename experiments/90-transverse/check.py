"""Check the envelope predictions, full-field records and independent 87 overlap."""
import csv
from itertools import product
from math import acos, atan2, log, pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AMPS = [.05,.1,.2,.3]
GRIDS = ["main","fine","time"]
ENDS = (8,16,24)
PURE = ("even","odd")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def close(a,b,tol=1e-10):
    np.testing.assert_allclose(a,b,rtol=tol,atol=tol)


def edges(A):
    # Nearest quarter-unit time, with exact half-step ties rounded up.
    return np.floor(np.arange(513)/(2*A*A)+.5+1e-8).astype(int)


def analytic(c,kind,tau):
    # Direct expression for squared gain. Avoid the 0/0 limit at the band edge.
    if kind=="odd":
        theta = tau*c*sqrt((.2+c*c)/12)
        return 1-.2/(.2+c*c)*np.sin(theta)**2
    if c*c<2.2:
        theta = tau*c*sqrt((2.2-c*c)/12)
        return 1+2.2/(c*c)*np.sinh(theta)**2
    theta = tau*c*sqrt((c*c-2.2)/12)
    return 1-2.2/(c*c)*np.sin(theta)**2


def bands():
    scan = [i/20 for i in range(5,39)]+[10/9,sqrt(1.1),sqrt(2.2)]
    remaining = set(product(AMPS,GRIDS,scan,PURE))
    table = {}
    for r in read(HERE/"bands.csv"):
        key = A,grid,c,kind = float(r["A"]),r["grid"],float(r["c"]),r["kind"]
        remaining.remove(key)
        assert float(r["beta"])==c*A
        bounds = edges(A)
        observed = np.array([float(r["g"+str(t)]) for t in ENDS])
        estimate = []
        for t in ENDS:
            tau = np.arange(bounds[8*(t-1)]+1,bounds[8*t]+1)*(.25*A*A)
            g = sqrt(np.mean(analytic(c,kind,tau)))
            close(g,float(r["model"+str(t)]))
            estimate.append(g)
        assert np.all((observed>0)&np.isfinite(observed))
        rate = log(observed[2]/observed[1])/8
        close(rate,float(r["rate"]))
        table[key] = observed,np.array(estimate),rate
    assert not remaining and len(table)==888
    return table


def all_cases():
    cases = set()
    for A,grid,c,kind,eta in product(AMPS,GRIDS,[.5,1.,1.7],PURE,[1e-6,.001,.01,.05]):
        if grid=="time" and (A not in [.1,.2] or c==1.7 or eta!=.01):
            continue
        if A==.05 and (eta not in [.001,.01] or c==1.7 or (c==.5 and kind=="even")):
            continue
        cases.add((A,grid,c,kind,eta))
    for A,g in product(AMPS[1:],GRIDS[:2]):
        cases |= {(A,g,1.,"zero",0.),(A,g,1.,"mixed",.01),(A,g,1.7,"wide",.01)}
    for g,eta in product(GRIDS[:2],[1e-6,.01,.05]):
        cases.add((.3,g,10/9,"skew",eta))
    return cases


def events(windows,signals):
    def first(mask,after=0):
        ids = np.flatnonzero(mask & (np.arange(len(mask))+8>after))
        return int(ids[0]+8) if after>=0 and len(ids) else -1

    a,b,T,R = windows.T
    active = first(T>=.30)
    low = first(T<=.10,active)
    again = first(T>=.30,low)
    near = first(R<=.10,active)
    theta = None
    if low>=0:
        x,y,X,Y = signals[low,-4:]
        if min(x*x+y*y,X*X+Y*Y)>.25**2:
            theta = abs(atan2(y*X-x*Y,x*X+y*Y))
    times = [first(a>=.10),first(b>=.10),active,low,again,near]
    return [j/8 if j>0 else -1 for j in times],theta


def load_trials():
    jobs = all_cases()
    trials = read(HERE/"trials.csv")
    assert len(jobs)==len(trials)==188
    z = np.loadtxt(HERE/"traces.csv",delimiter=",",skiprows=1).reshape(188,513,12)
    assert np.isfinite(z).all()
    assert (z[:,:,0]==np.arange(len(jobs))[:,None]).all()
    assert (z[:,:,1]==np.arange(513)).all()
    assert np.min(z[:,:,3:8])>=0
    assert np.max(z[:,:,4]+z[:,:,5]-z[:,:,6])<1e-11
    assert np.max(z[:,:,6]-z[:,:,7])<1e-11
    assert np.min(z[:,:,3])>0
    results = {}
    for i,(r,q) in enumerate(zip(trials,z,strict=True)):
        key = A,g,c,kind,eta = float(r["A"]),r["grid"],float(r["c"]),r["kind"],float(r["eta"])
        jobs.remove(key)
        beta = c*A/(2 if kind=="wide" else 1)
        radius = 6 if g=="fine" else 4
        assert int(r["id"])==i and int(r["radius"])==radius
        assert abs(float(r["beta"])-beta)<1e-13 and int(r["nx"])>4*radius
        assert int(r["ny"])>4*radius/beta and float(r["dt"])==(1/16 if g=="main" else 1/32)
        assert np.array_equal(4*q[:,2],edges(A))
        base = .5*A*A*(1+eta**2)
        close(q[0,3],base,1e-13)
        close(max(abs(q[:,3]/base-1)),float(r["drift"]),2e-12)
        secondary = 1-.01**2 if kind=="wide" else 0.
        close(q[0,4:8],np.array([1-secondary,secondary,1,1])*eta**2,1e-14)
        close(q[0,8:],[1,0,1,0])
        counts = np.diff(q[:,2])
        values = q[1:,4:8]
        sums = np.lib.stride_tricks.sliding_window_view(counts[:,None]*values,8,axis=0)
        denom = np.convolve(counts,np.ones(8),"valid")
        windows = np.sqrt(sums.sum(axis=2)/denom[:,None])
        close(np.max(windows,axis=0),[float(r[k]) for k in ("max1","max2","maxT","maxR")])
        close(windows[[8*t-8 for t in ENDS],0],[float(r[f"h1_{t}"]) for t in ENDS])
        times,theta = events(windows,q)
        assert times==[float(r[k]) for k in ("first1","first2","active","low","rebound","close")]
        if theta is None:
            assert not r["angle"]
        else:
            close(theta,float(r["angle"]))
        assert np.isfinite(float(r["forbidden"])) and float(r["forbidden"])>=0
        results[key] = r,q,windows
    assert not jobs
    for (A,g,c,kind,eta),(r,q,w) in results.items():
        baseline = results[A,g,1.,"even",.01][1]
        assert np.array_equal(q[:,-2:],baseline[:,-2:])
        if kind=="zero":
            close(q[:,8:10],baseline[:,-2:],1e-8)
    return results


def compare87(results):
    prior = HERE.parent/"87-ladders"
    index = {(int(r["N"]),r["grid"],float(r["ratio"])):int(r["id"])
             for r in read(prior/"trials.csv") if float(r["A"])==.3 and r["kind"]=="single"}
    original = np.loadtxt(prior/"traces.csv",delimiter=",",skiprows=1).reshape(-1,385,8)
    data = np.loadtxt(HERE/"matched.csv",delimiter=",",skiprows=1).reshape(6,385,3)
    assert (data[:,:,1]==np.arange(385)).all() and (data[:,:,2]>=0).all()
    errors = []
    for g,eta in product(GRIDS[:2],[1e-6,.01,.05]):
        row = results[.3,g,10/9,"skew",eta][0]
        match = data[data[:,0,0]==int(row["id"])]
        assert len(match)==1 and (match[0,:,0]==int(row["id"])).all()
        p = match[0,:,2]
        close(p[0],(.3*eta)**2,1e-15)
        for n in [45,117]:
            prior_curve = original[index[n,g,eta],:,3]
            for t in [96,192,384]:
                gain = lambda x:sqrt(np.mean(x[t-48:t+1]))/(.3*eta)
                previous = gain(prior_curve)
                errors.append(abs(gain(p)-previous)/max(1,previous))
    return np.array(errors)


def coefficients(w2):
    # Deliberately leave two half-flows separate across successive steps.
    w = np.sqrt(w2)
    outer = 1/(16*(2-np.cbrt(2)))
    for step in (outer,1/16-2*outer,outer):
        angle = step*w/2
        yield np.cos(angle),np.sin(angle)/w,-np.sin(angle)*w,step


def replay_band(table):
    # Reconstruct six rows with direct evaluation on a circle, instead of
    # the coefficient convolution used to generate the reference table.
    A = .2
    choices = list(product([.5,1.,1.7],PURE))
    modes = np.arange(-4,5)
    angles = 2*pi*np.arange(24)/24
    to_grid = np.exp(1j*np.outer(modes,angles))
    to_modes = to_grid.conj().T/24
    beta = np.array([0]+[c*A for c,_ in choices])
    w2 = 2+beta[:,None]**2+modes**2
    kicks = list(coefficients(w2))*4
    h = np.zeros_like(w2)
    p = np.zeros_like(w2)
    p[0,3] = p[0,5] = A/sqrt(2)
    p[1:,3] = 1/sqrt(2)
    p[1:,5] = np.array([1,-1]*3)/sqrt(2)
    samples = [np.ones(6)]
    end = edges(A)
    for _ in range(end[8*24]):
        for a,b,d,dt in kicks:
            h,p = a*h+b*p,a*p+d*h
            fields = h@to_grid
            u = fields[0].real
            force = fields*(6*u+3*u*u)
            force[0] = u*u*(3+u)
            p -= dt*(force@to_modes).real*(w2<=18)
            h,p = a*h+b*p,a*p+d*h
        samples.append((p[1:]**2+w2[1:]*h[1:]**2).sum(axis=1))
    observed = np.array([table[A,"main",c,kind][0] for c,kind in choices])
    for j,t in enumerate(ENDS):
        computed = np.mean(samples[end[8*(t-1)]+1:end[8*t]+1],axis=0)
        close(np.sqrt(computed),observed[:,j],1e-8)


def replay_field(results):
    # Full complex rectangular FFT on a different grid, through slow time 12.
    # Build all three launches directly from the physical waveforms.
    A,eta=.3,.01
    x,y = 2*pi*np.arange(20)[:,None]/20,2*pi*np.arange(64)/64
    modes_x = np.rint(np.fft.fftfreq(20)*20)[:,None]
    modes_y = np.rint(np.fft.fftfreq(64)*64)
    use = np.where(modes_x**2+(A*modes_y)**2<=16)
    n = modes_y[use[1]]
    w2 = 2+modes_x[use[0],0]**2+(A*n)**2
    kicks = list(coefficients(w2))*4
    base = A*sqrt(2)*np.cos(x)*np.ones_like(y)
    init = [base,base+2*eta*A*np.cos(x)*np.cos(y),base+2*eta*A*np.sin(x)*np.sin(y)]
    p = (np.fft.fft2(init)/(20*64))[:,use[0],use[1]]
    h = np.zeros_like(p)
    work = np.zeros((3,20,64),complex)
    end = edges(A)
    for j in range(1,12*8+1):
        samples = []
        for _ in range(end[j]-end[j-1]):
            for a,b,d,dt in kicks:
                h,p = a*h+b*p,a*p+d*h
                work[:,use[0],use[1]] = h
                z = np.fft.ifft2(work).real*(20*64)
                force = np.fft.fft2(3*z*z+z*z*z)/(20*64)
                p -= dt*force[:,use[0],use[1]]
                h,p = a*h+b*p,a*p+d*h
            power = (np.abs(p[1:])**2+w2*np.abs(h[1:])**2)/A**2
            delta = (np.abs(p[1:]-p[0])**2+w2*np.abs(h[1:]-h[0])**2)/A**2
            samples.append([power[:,abs(n)==1].sum(axis=1),power[:,abs(n)==2].sum(axis=1),
                            power[:,n!=0].sum(axis=1),delta.sum(axis=1)])
        observed = [results[A,"main",1.,kind,eta][1][j,4:8] for kind in PURE]
        close(np.mean(samples,axis=0).T,observed,1e-8)


def model_checks(table):
    # Retain failures of the predictions as experimental outcomes.
    errors,flags = {},[]
    edges_out = {}
    for key,(g,model,rate) in table.items():
        A,grid,c,kind = key
        errors[key] = max(abs(g-model)/np.maximum(model,1))
        if grid!="main":
            ref = table[A,"main",c,kind][0]
            if max(abs(g-ref)/np.maximum(1,ref))>.05:
                flags.append(key)
    for A,grid in product(AMPS,GRIDS):
        even = {c:(g[-1],rate) for (a,h,c,k),(g,_,rate) in table.items()
                if (a,h,k)==(A,grid,"even")}
        odd = [g[-1] for (a,h,c,k),(g,_,_) in table.items() if (a,h,k)==(A,grid,"odd")]
        winner = max(even,key=lambda c:even[c][1])
        highest = max((c for c,(g,rate) in even.items() if g>4),default=0)
        inside = min(g for c,(g,rate) in even.items() if c<=1.35)
        outside = max(g for c,(g,rate) in even.items() if c>=1.60)
        edges_out[A,grid] = winner,highest,inside,outside,max(odd)
    return errors,flags,edges_out


def nonlinear_checks(table,results):
    tiny,changes,delay = {},{},{}
    for key,(r,q,w) in results.items():
        A,grid,c,kind,eta = key
        if eta==1e-6 and kind in PURE:
            predicted = table[A,grid,c,kind][0]
            observed = w[[8*t-8 for t in ENDS],0]/eta
            tiny[key] = max(abs(observed-predicted)/np.maximum(1,predicted))
        if grid!="main":
            baseline = results[A,"main",c,kind,eta][2]
            change = abs(w-baseline)
            changes[key] = change[:24*8-7].max(),change[24*8-7:].max()
    for A,g in product(AMPS,GRIDS):
        if g=="time":
            continue
        for c,kind,column in [(1.,"even","first1"),(.5,"odd","first2")]:
            a,b = (float(results[A,g,c,kind,seed][0][column]) for seed in [.001,.01])
            delay[A,g,kind] = a-b if min(a,b)>0 else None
    return tiny,changes,delay


def phase_forecasts(results):
    target = 2*pi-4*acos(1/sqrt(2.2))
    observations = {}
    for A,grid,eta in product(AMPS[:2],GRIDS[:2],[.001,.01]):
        row,z,_ = results[A,grid,1.,"even",eta]
        phase = None
        if row["angle"]:
            j = round(8*float(row["low"]))
            x,y,X,Y = z[j,8:]
            phase = np.angle(complex(x,y)*complex(X,-Y))
            close(abs(phase),float(row["angle"]))
        observations[A,grid,eta] = phase
    magnitude = sum(angle is not None and abs(abs(angle)-target)<=.2 for angle in observations.values())
    signed = sum(angle is not None and 0<angle<pi for angle in observations.values())
    return observations,magnitude,signed


def check():
    table = bands()
    replay_band(table)
    results = load_trials()
    replay_field(results)
    errors = compare87(results)
    model,flags,thresholds = model_checks(table)
    tiny,changes,delays = nonlinear_checks(table,results)
    angles,magnitude,signed = phase_forecasts(results)
    print("90   Verified 888 linearized cases, 188 nonlinear runs and "
          f"{len(errors)} comparisons with experiment 87. "
          f"Phase forecast: {magnitude}/8 distances, {signed}/8 signs.")


if __name__=="__main__":
    check()
