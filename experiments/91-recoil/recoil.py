"""Launch and test drifting clouds with measured axial momentum. Run python run.py 91."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
import ctypes as C
from dataclasses import dataclass
from math import asin, ceil, pi
import os
from pathlib import Path
import subprocess

import numpy as np

import profiles
import tails


HERE = Path(__file__).resolve().parent
START = ("id h dt radius width separation wl wr angle cancel beats end "
         "el er amplitude delta initial_l initial_r kick_l kick_r launch_l launch_r "
         "limit minimum low high")
TRACE = ("time ql qr pl pr sinkl sinkr transfer work defect flux stress wall_l wall_r "
         "damp_l damp_r chain_l chain_r half mid lpeak lcenter rpeak rcenter left right")
CYCLE = ("id j nominal dl dr limit crossings tick time count l0 l1 b0 b1 "
         "single_limit single_crossings single_tick single_time single_count "
         "single_l0 single_l1 single_b0 single_b1")
SAMPLE = 1.2
PRIMARY = .984


@dataclass(frozen=True)
class Launch:
    h: float
    radius: int
    width: int
    separation: int
    wl: float
    wr: float
    angle: float
    cancel: int
    beats: int
    end: int

    @property
    def dt(self):
        return .4*self.h

    @property
    def rates(self):
        return self.wl,self.wr

    @property
    def delta(self):
        return 2*(asin(self.wl*self.dt/2)-asin(self.wr*self.dt/2))/self.dt

    @property
    def grid(self):
        return self.h,self.radius,self.width,self.separation

    @property
    def pair(self):
        return bool(self.wl and self.wr)


def cases():
    for h in (.5,1/3,.25):
        for radius,width in (((48,80),) if h==.25 else ((48,80),(72,104))):
            main = h != .25 and radius == 48
            for distance in ((40,48,56) if radius==48 else (48,)):
                grid = h,radius,width,distance
                longest = 0
                for w in ((.976,.978,.980) if main else (.978,)):
                    n = 2 if h==.25 else (16 if w==.978 and distance==48 else 8)
                    span = 24*ceil(2*pi/(PRIMARY-w)/24)
                    end = n*span
                    longest = max(longest,end)
                    yield Launch(*grid,0.,w,0,0,0,end)
                    for angle in (-1,1):
                        for cancel in (0,1):
                            yield Launch(*grid,PRIMARY,w,angle,cancel,n,end)
                    if main and w==.978:
                        for angle in (-.5,.5,0,2):
                            yield Launch(*grid,PRIMARY,w,angle,0,n,end)
                        if distance==48:
                            for cancel in (0,1):
                                yield Launch(*grid,w,PRIMARY,-1,cancel,8,8*span)
                yield Launch(*grid,PRIMARY,0.,0,0,0,longest)


def solver():
    binary = HERE/"momentum.so"
    subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-shared","-fPIC",
                    "-ffp-contract=off",str(HERE/"momentum.cpp"),"-o",str(binary)],check=True)
    kernel = C.CDLL(str(binary)).momentum
    i,d,p = C.c_int,C.c_double,C.c_void_p
    kernel.argtypes = [i,i,d,d,i,p,p,p,p]
    kernel.restype = None

    def step(h,dt,n,cur,old,gamma,ledger):
        if n and ledger.size==6:  # 71's throwaway step for the launch
            ledger = np.zeros(13)
        args = cur,old,gamma,ledger
        assert all(a.flags.c_contiguous and a.dtype==np.float64 for a in args)
        assert cur.shape==old.shape==(3,*gamma.shape) and gamma.shape[1]%2==0
        assert ledger.size==(13 if n else 2)
        kernel(*gamma.shape,h,dt,n,*(a.ctypes.data for a in args))
        return (old,cur) if n%2 else (cur,old)
    return step


def gradient(field,h):
    out = np.diff(np.pad(field,((0,0),(0,0),(1,1)),mode="edge"),axis=2)
    return (out[:,:,1:]+out[:,:,:-1])/(2*h)


def halves(values,vol):
    return (values*vol).reshape(len(vol),2,-1).sum(axis=(0,2))


def momentum(f,velocity,h,vol):
    return -halves(np.sum(velocity*gradient(f,h),axis=0),vol)


def test(step):
    """Verify all momentum terms separately on a small irregular damped state."""
    h,dt = .5,.2
    rng = np.random.default_rng(91)
    now = rng.normal(size=(3,5,14))*.3
    now[0] += 1
    old = now+.06*rng.normal(size=now.shape)
    gamma = rng.uniform(size=now.shape[1:])
    area = 2*pi*h*h*(np.arange(5)+.5)[:,None]
    mass = area*h
    combined = np.zeros(13)
    final,_ = step(h,dt,5,now.copy(),old.copy(),gamma,combined)
    together = np.zeros(13)
    for _ in range(5):
        out = np.zeros(13)
        nxt,_ = step(h,dt,1,now.copy(),old.copy(),gamma,out)
        together += out
        u,x,y = now
        p,d = x*x+y*y,1-u*u
        grad = np.array([(4.5*p-d)*u,(1-4.5*d+16*p)*x,(1-4.5*d+16*p)*y])
        pot = (d-4.5*p)**2/4+p/2+(16-4.5**2)*p*p/4
        dz = gradient(now,h)
        dp = np.gradient(pot,h,axis=1)
        dp[:,[0,-1]] *= .5
        residual = dt*halves(np.sum(grad*dz,axis=0)-dp,mass)
        damp = .5*halves(np.sum((nxt-old)*dz,axis=0)*gamma,mass)
        np.testing.assert_allclose(out[9:],[*damp,*residual],rtol=0,atol=1e-11)
        for j,(a,b) in enumerate(((6,7),(0,0),(-1,-1))):
            dv = (nxt-now)/dt
            pressure = pot[:,a]+pot[:,b]-np.sum(dv[:,:,a]*dv[:,:,b]+
                                                ((now[:,:,a]-now[:,:,b])/h)**2,axis=0)
            dr = np.diff(now,axis=1)/h
            load = .5*dt*(area[:,0]@pressure+2*pi*h*h*np.arange(1,5)@
                           np.sum(dr[:,:,a]*dr[:,:,b],axis=0))
            assert abs(out[6+j]-load)<1e-11
        change = momentum(nxt,(nxt-now)/dt,h,mass)-momentum(now,(now-old)/dt,h,mass)
        np.testing.assert_allclose(change,np.diff(out[[7,6,8]])+residual+damp,atol=1e-11,rtol=0)
        old,now = now,nxt
    np.testing.assert_allclose(combined,together,rtol=0,atol=1e-11)
    assert np.array_equal(now,final)


def static(c,data,rho,z):
    """Evaluate the proposed tail stress directly on the plane z=0."""
    h,d = c.h,c.separation/2
    velocity = np.zeros((3,len(rho),z.size))
    terms = []
    for w,center,angle in ((c.wl,-d,0),(c.wr,d,c.angle)):
        if not w:
            continue
        r,_,v,_ = data[w]
        def at(x,y):
            return np.interp(np.hypot(x,y-center),r,v)
        g = 1j**(1+angle)*w*np.sqrt(1-(w*c.dt/2)**2)*at(rho,z)
        velocity[1] += g.real
        velocity[2] += g.imag
        x = rho[:,0]
        terms.append(np.array([at(x,0),(at(x+h,0)-at(x-h,0))/(2*h),
                               (at(x,h)-at(x,-h))/(2*h)]))
    amplitude = 0.
    if c.pair:
        v,radial,axial = terms[0]*terms[1]
        amplitude = 2*pi*h*(rho[:,0]@((1-c.wl*c.wr)*v+radial-axial))
    return amplitude,velocity


def prepare(c,data,step):
    h,dt = c.h,c.dt
    params = "new",h,dt,c.radius,c.width,c.separation/2,c.wl,c.wr,c.angle
    f,b,gamma,rho,z = tails.start(params,data,step)
    volume = 2*pi*h*h*rho
    amplitude,v = static(c,data,rho,z)
    initial = momentum(f,v,h,volume)
    kick = np.zeros(2)
    if c.cancel:
        dz = gradient(f,h)
        for i,center in enumerate((-c.separation/2,c.separation/2)):
            weight = np.maximum(0,1-(rho*rho+(z-center)**2)/144)**2
            kick[i] = initial[i]/np.sum(weight*volume*np.sum(dz*dz,axis=0))
            delta = kick[i]*weight*dz
            v += delta
            b -= dt*(1+dt*gamma/2)*delta
    launched = momentum(f,v,h,volume)
    if c.cancel:
        assert max(abs(launched))<1e-10
    return f,b,gamma,volume,z,[amplitude,c.delta,*initial,*kick,*launched]


def read(c,t,now,old,gamma,volume,z,ledger,step):
    h,dt = c.h,c.dt
    m = z.size//2
    energy = np.zeros(2)
    step(h,dt,0,now,old,gamma,energy)
    charges = halves((old[1]*now[2]-old[2]*now[1])/dt,volume)
    axial = momentum(now,(now-old)/dt,h,volume)
    power = now[1]**2+now[2]**2
    mid = power[:,m-1:m+1].max()
    centers = []
    good = True
    nr = round((c.radius-16)/h)
    for i,(lo,hi) in enumerate(((round(24/h),m),(m,z.size-round(24/h)))):
        u = power[:nr,lo:hi]
        peak = u.max()
        weights = u*u*volume[:nr]
        center = (weights*z[:,lo:hi]).sum()/weights.sum() if weights.any() else 0.
        if c.rates[i] and (peak<=.04 or (2*i-1)*center<10 or (c.pair and mid>=.01*peak)):
            good = False
        centers.extend((peak,center))
    return [t,*charges,*axial,*ledger,energy[1],mid,*centers],good


def simulate(c,data,masses,step):
    h,dt = c.h,c.dt
    now,old,gamma,volume,z,params = prepare(c,data,step)
    step_count = round(SAMPLE/dt)
    assert abs(step_count*dt-SAMPLE)<1e-10
    slots = [round((c.width+sign*c.separation/2)/h) for sign in (-1,1)]
    signal = np.zeros((round(c.end/SAMPLE)+1,2),complex)
    y = []
    limit = c.end
    ledger = np.zeros(13)
    for j in range(len(signal)):
        if j:
            now,old = step(h,dt,step_count,now,old,gamma,ledger)
        for i,k in enumerate(slots):
            signal[j,i] = .5*(now[1,0,k-1]+now[1,0,k]+1j*(now[2,0,k-1]+now[2,0,k]))
        if j%20==0:
            row,ok = read(c,j*SAMPLE,now,old,gamma,volume,z,ledger,step)
            if not ok:
                # A center comparison needs two valid centroid brackets.
                assert j>0
                limit = min(limit,(j-20)*SAMPLE)
            y.append(row)
    active = np.array(c.rates)>0
    angle = np.unwrap(np.angle(signal),axis=0)
    delta = np.diff(angle[:,active],axis=0)
    low = np.min(abs(signal[:,active]),axis=1)
    invalid = low<=.05
    invalid[1:] |= ((delta<=0)|(delta>=.9*pi)).any(axis=1)
    if invalid.any():
        limit = min(limit,(np.argmax(invalid)-1)*SAMPLE)
    phase = (angle-angle[0])/(2*pi)
    phase[:,~active] = 0
    table = np.column_stack((y,phase[::20]))
    assert np.isfinite(table).all() and np.isfinite(phase).all()
    history = dict(zip(TRACE.split(),table.T,strict=True))
    balances(history)
    launch = [h,dt,c.radius,c.width,c.separation,*c.rates,c.angle,c.cancel,c.beats,c.end,
              masses[c.wl],masses[c.wr],*params,limit,low.min(),delta.min(),delta.max()]
    print("Measured",c,"limit",limit,flush=True)
    return launch,history,phase,limit


def balances(y):
    q = y["transfer"]
    s = y["stress"]
    for v in (y["ql"]+y["sinkl"]+q,y["qr"]+y["sinkr"]-q,
              y["half"]+y["work"]-y["defect"],
              y["pl"]-s+y["wall_l"]-y["damp_l"]-y["chain_l"],
              y["pr"]+s-y["wall_r"]-y["damp_r"]-y["chain_r"]):
        assert np.max(abs(v-v[0]))<1e-7


def crossing(turns,limit,j,orientation=1):
    if turns is None:
        return [None]*9
    length = round(limit/SAMPLE)+1
    left,right = turns[:length].T
    b = orientation*(left-right)
    hits = np.flatnonzero((b[:-1]<j)&(b[1:]>=j))
    if not len(hits):
        return [limit,0]+[None]*7
    a = hits[0]
    x = (j-b[a])/(b[a+1]-b[a])
    return [limit,len(hits),a,(a+x)*SAMPLE,left[a]+x*(left[a+1]-left[a]),
            left[a],left[a+1],b[a],b[a+1]]


def writer(stack,name,fields):
    f = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
    out = csv.writer(f,lineterminator="\n")
    schema = fields.split()
    out.writerow(schema)

    def emit(*row):
        assert len(row)==len(schema)
        out.writerow([f"{v:.13g}" if isinstance(v,(float,np.floating)) else v for v in row])
    return emit


def save(stack,catalog,results):
    launch = writer(stack,"launches",START)
    history = writer(stack,"history","id "+TRACE)
    cycle = writer(stack,"cycles",CYCLE)
    single = {(*c.grid,*c.rates):result for c,result in zip(catalog,results) if not c.pair}
    for i,(c,(settings,y,phase,limit)) in enumerate(zip(catalog,results)):
        launch(i,*settings)
        for row in zip(*y.values(),strict=True):
            history(i,*row)
        if not c.pair:
            continue
        isolated = None
        span = None
        if c.wl==PRIMARY:
            a = single[*c.grid,c.wl,0.]
            b = single[*c.grid,0.,c.wr]
            isolated = a[2][:len(phase)]+b[2][:len(phase)]
            span = min(a[3],b[3],c.end)
        for j in range(1,c.beats+1):
            t = j*2*pi/abs(c.delta)
            shifts = [np.interp(t,y["time"],y[k])-y[k][0] if t<=limit else None
                      for k in ("lcenter","rcenter")]
            coupled = crossing(phase,limit,j,np.sign(c.delta))
            cycle(i,j,t,*shifts,*coupled,*crossing(isolated,span,j))


def main():
    step = solver()
    test(step)
    catalog = list(cases())
    assert len(catalog)==len(set(catalog))==154
    data = {}
    masses = {0.:0.}
    for w in (.976,.978,.980,.984):
        r,u,v,_ = data[w] = profiles.at_frequency(w,.0625,128)
        masses[w] = profiles.energy(r[1:-1],np.array((u[1:-1],v[1:-1])),w)[0]
    with ThreadPoolExecutor(max_workers=min(2,int(os.environ.get("WORKERS","2")))) as pool:
        results = list(pool.map(lambda c:simulate(c,data,masses,step),catalog))
    with ExitStack() as stack:
        save(stack,catalog,results)


if __name__=="__main__":
    main()
