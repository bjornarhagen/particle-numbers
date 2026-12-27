"""Forecast from the launch only, then run the damped ring. Run python run.py 83."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
from itertools import product
from math import copysign, floor, pi, sqrt
import os
from pathlib import Path

import numpy as np

import slips


HERE = Path(__file__).resolve().parent
FAMILIES = ("cosine","skew","wide","split","short","remote")
GAMMAS = (.08,.12,.16)
STRENGTHS = (.85,1.10,1.45,1.70,1.95,2.15,2.55,2.85,3.25,3.95,4.55,5.15,5.95,6.85,7.65,8.25)
EXTRA = (1.70,2.85,4.55,6.85)
GRIDS = (("base",.125,.05),("fine",.0625,.025),("finer",.03125,.0125),("time",.125,.025))
PREDICTIONS = ("setting family gamma strength mirror model blend smoothing raw turns "
               "remote_raw remote raw32 remote32")
TRIALS = ("id setting grid h dt energy0 half0 half work defect error max_charge late_min "
          "late_edge energy turns sparse margin ambiguous mismatch last_tick resolved "
          "local_ac_p local_ac_m far_ac_p far_ac_m local_bd_p local_bd_m far_bd_p far_bd_m")
EVENTS = slips.EVENTS+" before after"
SNAPSHOT = "id real imag margin"


def settings():
    for family,gamma,a in product(FAMILIES,GAMMAS,STRENGTHS):
        yield family,gamma,a,0
        if a==4.55:
            yield family,gamma,a,1


def grids(key):
    return GRIDS if key[2] in EXTRA and not key[3] else GRIDS[:2]


def ramp(kind,x,center,width):
    t = np.clip((x-center)/width+.5,0,1)
    if kind=="H":
        return t**4*(35+t*(-84+t*(70-20*t)))
    if kind=="C":
        return t-np.sin(2*pi*t)/(2*pi)
    if kind=="U":
        t = t*t
    if kind=="D":
        t = (1-t)**2
    q = t**3*(10+t*(-15+6*t))
    return 1-q if kind=="D" else q


def axis(h):
    return (np.arange(round(256/h))+.375)*h-32


def speed(key,h):
    family,_,a,mirror = key
    x = axis(h)
    ref = ramp("Q",x,0,4)-ramp("Q",x,138,144)
    if family=="old":
        return a*(ref-ref.mean())
    if mirror:
        x = (32-x)%256-32
    if family=="cosine":
        g = ramp("C",x,0,5)-ramp("C",x,140,156)
    elif family=="skew":
        g = ramp("U",x,0,7)-ramp("D",x,130,128)
    elif family=="wide":
        g = ramp("H",x,0,18)-ramp("C",x,129,170)
    elif family=="split":
        g = .55*ramp("H",x,-7,4)+.45*ramp("H",x,7,4)-ramp("H",x,128,136)
    elif family=="short":
        g = ramp("C",x,0,5)-ramp("C",x,120,34)
    elif family=="remote":
        g = ramp("H",x,0,5)-.45*ramp("H",x,100,12)-.55*ramp("H",x,154,24)
    else:
        raise ValueError(family)
    return a*(g-g.mean())*(ref.std()/g.std())


def mechanistic(key,h,weight,c):
    s = speed(key,h)
    gamma = key[1]
    omega = 2/sqrt(3)*np.sinh(np.arcsinh(1.5*sqrt(3)*s)/3)
    assert np.max(abs(omega+omega**3-s))<1e-11
    angle = ((1-weight)*(3*omega-2*np.arctan(omega))+weight*s)/gamma
    if c:
        mode = 2*pi*np.fft.rfftfreq(len(s),h)
        angle = np.fft.irfft(np.fft.rfft(angle)*np.exp(-.5*(mode*c/gamma)**2))
    gradient = (np.roll(angle,-1)-angle)/h
    net = h*(np.clip(gradient,-1/sqrt(3),1/sqrt(3))-gradient)/(2*pi)
    local = abs(axis(h))<=12
    return net.sum(),net[~(local & np.roll(local,-1))].sum()


def training():
    with (HERE/"trials72.csv").open() as f:
        old = {(float(row["gamma"]),float(row["strength"])):int(row["turns"])
               for row in csv.DictReader(f) if row["kind"]=="main" and float(row["h"])==.125}
    assert len(old)==24
    choices = []
    for weight,c in product((0,.2,.4,.6,.8,1),[i/10 for i in range(9)]):
        error = sum(abs(mechanistic(("old",gamma,a,0),1/64,weight,c)[0]-w)
                    for (gamma,a),w in old.items())/len(old)
        choices.append((error,weight,c))
    error,weight,c = min(choices)
    print("Training MAE",error,"blend",weight,"smoothing",c,flush=True)
    return old,(weight,c)


def nearest(value):
    return int(copysign(floor(abs(value)+.5),value))


def predict(index,key,old,fit):
    family,gamma,a,mirror = key
    sign = -1 if mirror else 1
    strengths = sorted({x for g,x in old})
    ng = .16 if gamma>=.12 else .08
    na = min(strengths,key=lambda x:abs(round(100*x)-round(100*a)))
    interpolated = {g:np.interp(a,strengths,[old[g,x] for x in strengths]) for g in (.08,.16)}
    t = (1/gamma-1/.16)/(1/.08-1/.16)
    approx = interpolated[.16]+t*(interpolated[.08]-interpolated[.16])
    baseline = {"zero":0,"three":-3,"nearest":old[ng,na],"interpolate":approx,
                "contrast":-np.ptp(speed(key,1/64))/(2*pi*gamma)}
    for model,raw in baseline.items():
        value = sign*raw
        yield index,*key,model,None,None,value,nearest(value),None,None,None,None
    for model,(weight,c) in (("linear",(1,0)),("rotor",(0,0)),("blend",fit)):
        total,far = mechanistic(key,1/64,weight,c)
        total32,far32 = mechanistic(key,1/32,weight,c)
        yield index,*key,model,weight,c,total,nearest(total),far,nearest(far),total32,far32


def forecast(keys):
    old,fit = training()
    with (HERE/"predictions.csv").open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(PREDICTIONS.split())
        for index,key in enumerate(keys):
            writer.writerows(predict(index,key,old,fit))


def snapshot(i,u):
    arcs = u.reshape(128,-1)
    z = arcs[:,0]
    next_z = np.roll(z,-1)
    product = z.conj()*next_z
    floor = np.minimum((z.conj()[:,None]*arcs).real.min(axis=1),product.real)
    sparse = round(np.angle(product).sum()/(2*pi))
    row = i,*(" ".join(map(str,v)) for v in (z.real,z.imag,floor))
    return sparse,floor.min(),row


def check_events(i,h,ticks,events):
    # Reconcile *all* winding samples, including those without a recorded patch.
    steps = events[:,0].astype(int)
    end = int(ticks[-1,0])
    timeline = np.full(end+1,np.nan)
    timeline[ticks[:,0].astype(int)] = ticks[:,-1]
    counts = []
    mismatch = 0
    ambiguous = int(events[:,6].sum())
    x = axis(h)[events[:,1].astype(int)]
    local = (x>=-12)&(x+h<=12)
    for triangles in (events[:,2:4],events[:,4:6]):
        jumps = np.bincount(steps,weights=triangles.sum(axis=1),minlength=end+1)
        residual = np.cumsum(jumps)[ticks[:,0].astype(int)]-ticks[:,-1]
        mismatch = max(mismatch,int(np.max(abs(residual))))
        for region in (local,~local):
            counts.extend(int(np.sum(triangles[region]==sign)) for sign in (1,-1))
    rows = []
    for step,patch in zip(steps,events,strict=True):
        pair = [int(n) if np.isfinite(n) else None for n in timeline[step-1:step+1]]
        rows.append((i,*map(int,patch[:7]),*patch[7:],*pair))
    return ambiguous,mismatch,int(steps.max(initial=0)),counts,rows


def simulate(kernel,case):
    i,index,key,(name,h,dt) = case
    gamma = key[1]
    initial = speed(key,h)
    end,early,stride = (round(t/dt) for t in (640,120,4))
    log = np.empty((early+1+(end-early)//stride,4))
    patches = np.empty((slips.CAP,15))
    metrics = np.empty(8)
    u,v = np.empty(len(initial),complex),np.empty(len(initial),complex)
    arrays = initial,log,patches,metrics,u,v
    assert all(arr.flags.c_contiguous for arr in arrays)
    count = kernel(len(u),h,dt,gamma,end,early,stride,slips.CAP,*(arr.ctypes.data for arr in arrays))
    if count<0 or log[-1,0]!=end:
        raise ArithmeticError(("recording failure",case,count))
    ambiguous,mismatch,last,counts,events = check_events(i,h,log,patches[:count])
    sparse,margin,field = snapshot(i,u)
    turns = int(log[-1,-1])
    resolved = (not ambiguous and not mismatch and last<=early and metrics[7]>=.7
                and max(metrics[4:6])<1e-6 and margin>1e-8 and sparse==turns)
    trial = (i,index,name,h,dt,.5*h*np.sum(initial**2),*metrics,slips.energy(u,v,h),
             turns,sparse,margin,ambiguous,mismatch,last,int(resolved),*counts)
    return trial,events,field


def main():
    keys = list(settings())
    forecast(keys)
    kernel = slips.compile_ring()
    with ExitStack() as stack:
        def table(name,header):
            f = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            out = csv.writer(f,lineterminator="\n")
            out.writerow(header.split())
            return out
        trials,events,fields = table("trials",TRIALS),table("events",EVENTS),table("snapshot",SNAPSHOT)
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS","2"))))
        cases = [(index,key,grid) for index,key in enumerate(keys) for grid in grids(key)]
        assert len(cases)==756
        jobs = [(i,*case) for i,case in enumerate(cases)]
        for trial,patches,field in pool.map(lambda job:simulate(kernel,job),jobs):
            trials.writerow(trial)
            events.writerows(patches)
            fields.writerow(field)
            if (trial[0]+1)%10==0 or trial[0]+1==len(cases):
                print("Recorded",trial[0]+1,"of",len(cases),flush=True)


if __name__=="__main__":
    main()
