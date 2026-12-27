"""Certify exact future updates from two adjacent time layers. Run python run.py 115."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
import ctypes as C
from fractions import Fraction as F
from itertools import groupby
from math import pi, sqrt
import os
from pathlib import Path
from typing import NamedTuple

import numpy as np

import barriers
import chords
import slips


HERE = Path(__file__).resolve().parent
EPS = F(1,10**6)
PAD = F(1,10**4)
SCALE = 2**40
PROOF = ("H lower J a D E0 S0 R0 S1 S M lambda eta xi drag r R2 barrier loss "
         "direct_energy mid_energy induction direct midpoint")
LEGACY = "study id L h d gamma winding "+PROOF
CHECKS = "id time half chord winding "+PROOF
TRIALS = ("id family mask marks L h d strength gamma energy0 charge0 half0 half work "
          "defect error max_charge count bad mismatch angle turns last_change last_event "
          "first_direct first_midpoint chosen repeat resolved box_winding box_chord "
          "box_H box_error box_ok verified events")
CONTROL = "site previous_re previous_im current_re current_im next_re next_im kinetic gradient potential a"
MARKS = ((0,1,3,7,9,16),(0,1,3,7,19,21),(0,1,9,12,21,25),(0,1,12,16,19,25),
         (0,1,6,10,12,19),(0,1,6,10,19,21),(0,2,6,8,17,24),(0,2,6,9,11,17),
         (0,2,5,12,20,23),(0,2,5,9,12,21),(0,2,6,8,15,18),(0,2,6,9,15,17),
         (0,2,9,12,20,23),(0,2,11,14,18,21))


class Job(NamedTuple):
    index: int
    family: str
    mask: int
    marks: tuple
    L: int
    h: float
    d: float
    strength: float
    gamma: float


def jobs():
    result = []
    for family,width,A,gamma in (("even",8,2.235,.061),("septic",6,1.925,.079)):
        for i,m in enumerate(MARKS):
            for h in (.125,.0625):
                result.append(Job(len(result),family,i,m,27*width,h,.4*h,A,gamma))
    for i,A in enumerate((3.9509994349963455,3.9509994369963457)):
        result.append(Job(len(result),"split",1133+i,(),256,1/32,.0125,A,.08))
    return result


def root(x):
    return barriers.root(x,True)


def proof(L,h,d,gamma,winding,H,lower):
    # Every decision here uses rational comparisons, including square-root enclosures.
    c = d/h
    a = 1-c*c-d*d/2
    if a<=0 or d*gamma>2 or gamma<=0 or H<=0:
        raise ValueError("Outside the proof assumptions")
    J = 26*H/25
    D2 = 2*d*d*J/(a*h)
    D = root(D2)
    p = root(J/h)
    E = J*max(1+h*h/6,d*d*(p/2+D2/32)/a)
    S0 = root(1+2*p+D2/4)
    R0 = root(1+2*root(E/L))
    def enough(k):
        s = F(k,1000)
        return s>R0 and barriers.root(F(2))*((s**3-R0**3)/3-(s-R0))>E
    lo = int(R0*1000)
    hi = lo+1
    while not enough(hi):
        hi *= 2
    while hi>lo+1:
        mid = (lo+hi)//2
        if enough(mid):
            hi = mid
        else:
            lo = mid
    S1 = F(hi,1000)
    S = min(S0,S1)
    M = S+D/2
    lam = 4*(1-c*c)+d*d*(1-3*M*M)
    eta,xi = 1-d*d*(M*M-1)/(2*a),1+d*d/(2*a)
    drag = gamma*lam*lam-8*d*S*D
    induction = lam>0 and eta>0 and drag>0 and xi<26*eta/25
    nu,t,r,B = barriers.barrier(L,abs(winding))
    star = max(r,D/2)
    loss = root(F(2))*(1-nu*nu)*(star-barriers.root(2*nu*nu))
    direct = (1+h*h/6)*(1+(c*c+d*d*M*M/2)/a)*J
    sharper = E+d*d*J/(4*a)
    ok1 = induction and t is not None and lower>r+EPS and direct+EPS<B
    ok2 = (induction and t is not None and star*star<=t and lower>star+D/2+EPS
           and sharper+EPS<B-loss)
    return (H,lower,J,a,D,E,S0,R0,S1,S,M,lam,eta,xi,drag,r,t,B,loss,direct,sharper,
            int(induction),int(ok1),int(ok2))


def legacy():
    snaps = groupby(barriers.data("final72"),key=lambda r:r["id"])
    for r,(index,lines) in zip(barriers.data("trials72"),snaps,strict=True):
        assert r["id"]==index
        h,d,gamma = (F(r[k]) for k in ("h","dt","gamma"))
        S = 10**36
        u,v = barriers.channels(lines,S)
        winding,sq,_ = barriers.polygon(u,v,S,h)
        H,_ = barriers.previous(u,v,S,h,d,gamma)
        assert winding==int(r["turns"])
        info = (256,h,d,gamma,winding)
        yield (72,index,*info,*proof(*info,H,barriers.root(sq)))
    for r in barriers.data("trials103"):
        if r["mark"]=="library":
            continue
        h,d,gamma = (F(r[k]) for k in ("h","dt","gamma"))
        L = int(r["width"])*int(r["n"])
        info = (L,h,d,gamma,int(r["turns"]))
        yield (103,r["id"],*info,*proof(*info,F(r["half"])+EPS,F(r["late_edge"])-EPS))


def checkerboard():
    h = d = F(1,8)
    a = 1-(d/h)**2-d*d/2
    try:
        proof(1,h,d,F(".06"),0,F(1),F(3,5))
    except ValueError:
        assert a<0
    else:
        raise AssertionError("Unstable step ratio accepted")
    for j in range(8):
        y = (-1)**j*4
        kinetic = F((2*y)**2,50)/(d*d)
        gradient = -F((2*y)**2,50)/(h*h)
        yield (j,3,-y,3,y,3,-y,kinetic,gradient,0,a)


def speed(job):
    n = round(job.L/job.h)
    if job.family=="split":
        x = (np.arange(n)+.375)*job.h-32
        def ramp(center,width,quartic=True):
            t = np.clip((x-center)/width+.5,0,1)
            return t**4*(35+t*(-84+t*(70-20*t))) if quartic else t**3*(10+t*(-15+6*t))
        sharp = .55*ramp(-7,4)+.45*ramp(7,4)
        f = sharp-ramp(128,136)
        scale = (ramp(0,4,False)-ramp(138,144,False)).std()/f.std()
        return np.roll(job.strength*(f-f.mean())*scale,-round(32/job.h))
    cells = n//27
    x = (np.arange(cells)+.5)/cells
    if job.family=="even":
        t = 2*np.minimum(x,1-x)
        v = t**3*(10+t*(-15+6*t))
    else:
        t = np.minimum(4*x,(1-x)/.75)
        v = t**4*(35+t*(-84+t*(70-20*t)))
    mu = (2/9)*v.mean()
    gain = job.strength/sqrt((2/9)*np.mean(v*v)-mu*mu)
    return gain*(np.kron([int(j in job.marks) for j in range(27)],v)-mu)


def instrument():
    # Only the two readouts change. The recurrence and event scanner stay untouched.
    code = chords.replace_once(chords.source(),"*log++=std::sqrt(dip);","*log++=half;")
    code = chords.replace_once(code,"velocity[i]=(a-b)/(2*dt);","velocity[i]=b;")
    lib = chords.compile_source(code,HERE/"chords.so")
    i,f,p = C.c_int,C.c_double,C.c_void_p
    lib.ring.argtypes = [i,f,f,f,i,i,i,i,p,p,p,p,p,p]
    lib.ring.restype = i
    return lib.ring


def run(kernel,job,launch,stop):
    end = round(stop/job.d)
    series = np.empty((end+1,4))
    patches = np.empty((slips.CAP,15))
    stats = np.empty(8)
    u,b = np.empty(len(launch),complex),np.empty(len(launch),complex)
    arrays = launch,series,patches,stats,u,b
    assert all(x.flags.c_contiguous for x in arrays)
    count = kernel(len(u),job.h,job.d,job.gamma,end,min(end,round(120/job.d)),1,slips.CAP,
                   *(x.ctypes.data for x in arrays))
    if count<0 or series[-1,0]!=end:
        raise ArithmeticError((job.index,stop,count))
    return series,patches[:count].copy(),stats,u,b


def impulses(patches,series):
    ticks,indices = np.unique(patches[:,0].astype(int),return_inverse=True)
    logs = [ticks]
    mismatch = 0
    for cols in (patches[:,2:4],patches[:,4:6]):
        for sign in (1,-1):
            logs.append(np.bincount(indices,weights=(cols==sign).sum(axis=1)).astype(int))
        net = np.zeros(len(series),int)
        net[ticks] = logs[-2]-logs[-1]
        mismatch = max(mismatch,int(abs(np.cumsum(net)-series[:,3]).max()))
    return " ".join(map(str,np.column_stack(logs).ravel())),mismatch


def quantize(x):
    assert np.max(abs(x))*SCALE<2**50
    return list(zip(np.rint(x.real*SCALE).astype(np.int64).tolist(),
                    np.rint(x.imag*SCALE).astype(np.int64).tolist()))


def box(L,h,d,b,u):
    S = SCALE
    winding,sq,_ = barriers.polygon(u,b,S,h)
    K = G = V = A = D = X = 0
    for (p,q),(y,z) in zip(barriers.ring(u),barriers.ring(b),strict=True):
        h2 = sum((p[k]-y[k])**2 for k in (0,1))
        K += h2
        D = max(D,h2)
        G += sum((q[k]-p[k])*(z[k]-y[k]) for k in (0,1))
        pu,pb = (sum(t*t for t in point) for point in (p,y))
        V += (S*S-pu)*(S*S-pb)
        A = max(A,pu,pb)
        X = max(X,sum((q[k]-p[k])**2 for k in (0,1)),sum((z[k]-y[k])**2 for k in (0,1)))
    H = h*K/(2*d*d*S*S)+G/(2*h*S*S)+h*V/(4*S**4)
    e = F(1,S)
    A,D,X = (root(F(t,S*S)) for t in (A,D,X))
    delta = e*(2*A+e)
    err = L*(2*e*(D+e)/(d*d)+2*e*(X+e)/(h*h)+(2*(1+A*A)*delta+delta*delta)/4)
    return winding,barriers.root(sq)-e,H,err


def sample(kernel,job):
    launch = speed(job)
    series,patches,stats,terminal,_ = run(kernel,job,launch,320)
    assert series[0,1]==stats[0] and series[-1,1]==stats[1]
    h,d,gamma = (F(str(x)) for x in (job.h,job.d,job.gamma))
    checks = []
    for time in range(0,321,5):
        _,H,r,m = series[round(time/job.d)]
        values = proof(job.L,h,d,gamma,int(m),F(str(H))+PAD,F(str(r))-PAD)
        checks.append((job.index,time,H,r,int(m),*values))
    first = [next((t[1] for t in checks if t[k]),-1) for k in (-2,-1)]
    chosen = min((x for x in first if x>=0),default=320)
    point = checks[chosen//5]
    replay,events,_,u,b = run(kernel,job,launch,chosen)
    repeat = np.array_equal(series[:len(replay)],replay) and np.array_equal(
        patches[patches[:,0]<len(replay)],events)
    current,old = quantize(u),quantize(b)
    w,lower,total,error = box(job.L,h,d,old,current)
    box_ok = w==point[4] and lower>0 and lower>=point[6] and total+error<=point[5]
    states = [(job.index,side,*(" ".join(map(str,c)) for c in zip(*values)))
              for side,values in (("previous",old),("current",current))]
    log,mismatch = impulses(patches,series)
    last_event = int(patches[:,0].max(initial=0))
    last_change = int(np.flatnonzero(np.diff(series[:,3])).max(initial=-1)+1)
    bad = int(patches[:,6].sum())
    angle = round(np.angle(terminal.conj()*np.roll(terminal,-1)).sum()/(2*pi))
    initial = .5*job.h*np.sum(launch*launch)
    charge = job.h*(1+.5*job.d*job.gamma)*abs(launch.sum())
    resolved = (angle==series[-1,3] and bad==mismatch==0 and stats[4]<1e-6
                and abs(stats[5]-charge)<1e-6)
    verified = resolved and repeat and box_ok and any(point[-2:])
    row = (job.index,job.family,job.mask," ".join(map(str,job.marks)),*job[4:],
           initial,charge,*stats[:6],len(patches),bad,mismatch,angle,int(series[-1,3]),
           last_change,last_event,*first,chosen,int(repeat),int(resolved),w,lower,total,error,
           int(box_ok),int(verified),log)
    return row,checks,states


def main():
    csv.field_size_limit(8_000_000)
    with ExitStack() as stack:
        def write(name,header):
            f = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            writer = csv.writer(f,lineterminator="\n")
            writer.writerow(header.split())
            def emit(row):
                assert len(row)==len(header.split())
                writer.writerow([float(x) if isinstance(x,F) else x for x in row])
            return emit
        old = write("legacy",LEGACY)
        demo = write("controls",CONTROL)
        record = write("trials",TRIALS)
        check = write("checkpoints",CHECKS)
        layers = write("states","id side real imag")
        for row in checkerboard():
            demo(row)
        for row in legacy():
            old(row)
        print("Archived layers checked. Starting new checkpoints.",flush=True)
        kernel = instrument()
        workers = max(1,min(4,int(os.environ.get("WORKERS","2"))))
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))
        for row,checks,states in pool.map(lambda x:sample(kernel,x),jobs()):
            record(row)
            for point in checks:
                check(point)
            for pair in states:
                layers(pair)
            print("Recorded",row[0]+1,"of 58",flush=True)


if __name__=="__main__":
    main()
