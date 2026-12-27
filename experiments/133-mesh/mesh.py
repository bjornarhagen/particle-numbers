"""Launch the same physical pulse on distinct discrete grids. Run python run.py 133."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from typing import NamedTuple

import launch
import limits
import protect
import sites


HERE = Path(__file__).resolve().parent
GRIDS = {"C":(8,20),"C2":(8,40),"F":(16,40),"F2":(16,80),"G":(32,80)}
MARKS = {"A":(0,2,6,8,17,24),"B":(0,2,5,12,20,23),"P":(0,7,10)}
GAMMA = F(61,1000)
UNIT = 1<<40
TRIAL = ("case mask grid q rate normalization marks mean variance bits ticks peak_cap safe_bits "
         "candidates positive negative unresolved last_tick turns42 winding energy error certified "+
         protect.PROOF+" "+" ".join("limit_"+k for k in limits.TEST.split()))
CONTROL = "case bits tick safe_bits first_defect stop"
CONTACT = "case tick site positive negative time_lo time_hi space_lo space_hi"


class Job(NamedTuple):
    mask: str
    grid: str
    normalization: str

    @property
    def label(self):
        return self.mask+"-"+self.grid+("-sampled" if self.normalization=="sampled" else "")


def jobs():
    for name,grp in (("A",GRIDS),("B",("C","F")),("P",("C","C2","F"))):
        for grid in grp:
            yield Job(name,grid,"integral")
    for grid in ("C","F"):
        yield Job("A",grid,"sampled")


def initial(job,bits):
    q,r = GRIDS[job.grid]
    m = 8*q
    pulse = []
    for i in range(m):
        x = F(min(2*i+1,2*m-2*i-1),m)
        pulse.append(x**3*(10-15*x+6*x*x))
    mu = F(2,9)*sum(pulse)/m
    assert mu==F(1,9)
    moment = F(181,462) if job.normalization=="integral" else sum(x*x for x in pulse)/m
    variance = F(2,9)*moment-mu*mu
    factor = -F(447,200*r)*(1+GAMMA/(2*r))
    def older(x):
        return launch.signed_root((x-mu)*factor,variance,1<<bits)
    arms = [older(0)]*m,list(map(older,pulse))
    samples = [v for j in range(27) for v in arms[int(j in MARKS[job.mask])]]
    unit = [1<<bits]*(m*27)
    return (unit,samples),(unit,[0]*len(unit)),mu,variance


def advance(q,r,b,u,p0,p,p2):
    a,c = b
    x,y = u
    D = 4000*r
    k = 4000//r
    neighbor = k*q*q
    weight = 2*(D-neighbor)+k
    previous = (D-122)>>(p0-p)
    divisor = (D+122)<<(p-p2)
    bias = divisor//2
    shift = 2*p
    n = len(x)
    X,Y = [0]*n,[0]*n
    peak = 0
    for i in range(n):
        j = i+1 if i+1<n else 0
        v,w = x[i],y[i]
        sq = v*v+w*w
        if sq>peak:
            peak = sq
        nonlinear = -k*sq
        ux = weight*v+neighbor*(x[i-1]+x[j])-previous*a[i]
        uy = weight*w+neighbor*(y[i-1]+y[j])-previous*c[i]
        X[i] = (ux+((nonlinear*v)>>shift)+bias)//divisor
        Y[i] = (uy+((nonlinear*w)>>shift)+bias)//divisor
    return (X,Y),1-((-peak)>>(shift-16))


def precision(bits,r,t):
    return bits if bits==128 else bits-8*max(0,t)//r


def level(r,t):
    return 6 if t<20*r else 4 if t<40*r else 2


@lru_cache(None)
def factors(q,r,lam):
    d,h = F(1,r),F(1,q)
    a = 1-(d/h)**2-d*d*lam/4
    U2 = F(1,lam)+d*d/(4*a)
    growth = launch.sqrt_up(UNIT**2*d*d*U2/a)
    position = launch.sqrt_up(UNIT**2*2*U2/h)
    forcing = launch.sqrt_up((1+GAMMA*d/2)**2*216/(4*a*d*d))
    switch = launch.sqrt_up(UNIT**2*(1+d*d/(2*a)))
    return growth,position,forcing,switch


def terminal(job,old,current):
    q,r = GRIDS[job.grid]
    d,h = F(1,r),F(1,q)
    w,lower,H,err = protect.box(216,h,d,old,current)
    decision = protect.proof(216,h,d,GAMMA,w,H+err,lower)
    ok = int(lower>0 and any(decision[-2:]))
    state = limits.State("133",job.label,216,h,d,w,H+err,ok)
    shape = [float(x) if isinstance(x,F) else x for x in limits.tests(state)]
    return w,H,err,ok,*decision,*shape


def trajectory(job,bits):
    q,r = GRIDS[job.grid]
    b,u,mu,variance = initial(job,bits)
    coarse = launch.coarse(u,bits)
    bound = launch.sqrt_up(F(216*r*r,8))
    reason,least,defect = "success",bits,0
    profile,patches = [],[]
    for i in range(120*r+1):
        p0,p,p2 = (precision(bits,r,i+j) for j in (-1,0,1))
        lam = level(r,i)
        if lam!=level(r,i-1):
            bound = -((-bound*factors(q,r,lam+2)[3])>>40)
        grow,position,forcing,_ = factors(q,r,lam)
        safe = p+40-(bound*position-1).bit_length()
        least = min(safe,least)
        if safe<80:
            reason = "precision"
            break
        if i==120*r:
            break
        nxt,cap = advance(q,r,b,u,p0,p,p2)
        if cap>=256<<16:
            reason = "amplitude"
            break
        if i==0:
            D = 4000*r
            defect = max(abs((D+122)*v+(D-122)*w) for v,w in zip(nxt[1],b[1]))
        B = max((1+lam)<<16,3*cap-((1+lam)<<16))
        bound = -((-bound*((1<<56)+grow*B))>>(56+p-p2))+forcing
        if bits>128:
            after = launch.coarse(nxt,p2)
            cells,chord = launch.candidates(coarse,after)
            profile.append((job.label,bits,i,cap,bound.bit_length(),safe,chord))
            for j,pts in cells:
                patches.append((job.label,bits,i+1,j,*launch.classify(pts),
                                *(v for pnt in pts for v in pnt)))
            coarse = after
        b,u = u,nxt
        if bits>128 and (i+1)%1000==0:
            print("133",job.label,bits,i+1,"minimum safe bits",least,flush=True)
    control = (job.label,bits,i,least,defect,reason)
    if bits==128 or reason!="success":
        return control,None
    old,current = launch.nearest(b,p0),launch.nearest(u,p)
    summary = terminal(job,old,current)
    counts = [sum(t[k] for t in patches) for k in (4,5,6)]
    last = max((t[2] for t in patches if t[4] or t[5]),default=0)
    early = sum(t[4]-t[5] for t in patches if t[2]<=42*r)
    marks = " ".join(map(str,MARKS[job.mask]))
    trial = (job.label,job.mask,job.grid,q,r,job.normalization,marks,mu,variance,bits,i,
             max(t[3] for t in profile),least,len(patches),*counts,last,early,*summary)
    states = [(job.label,side,*(" ".join(map(str,x)) for x in zip(*layer)))
              for side,layer in (("old",old),("current",current))]
    return control,(trial,profile,states,patches)


def contacts(patches):
    rates = {job.label:GRIDS[job.grid][1] for job in jobs()}
    for row in patches:
        name,_,tick,site,p,n = row[:6]
        if p+n and tick>42*rates[name]:
            cell = sites.locate(p,n,list(zip(row[8::2],row[9::2])))
            yield name,tick,site,p,n,*cell.time,*cell.space


def main():
    if launch.HERE!=HERE:
        raise RuntimeError("Stage with python run.py 133.")
    controls,trials,profiles,states,patches = [],[],[],[],[]
    for job in jobs():
        for bits in (128,1280,1664,2176):
            control,result = trajectory(job,bits)
            controls.append(control)
            if result is not None:
                trial,profile,pair,cells = result
                trials.append(trial)
                profiles.extend(profile)
                states.extend(pair)
                patches.extend(cells)
                print("133",job.label,"through winding",trial[:20],flush=True)
                break
            if control[-1]=="amplitude":
                break
    launch.save("controls",CONTROL,controls)
    launch.save("trials",TRIAL,trials)
    launch.save("states",launch.STATE,states)
    launch.save("envelope",launch.PROFILE,profiles)
    launch.save("patches",launch.PATCH,patches)
    launch.save("contacts",CONTACT,contacts(patches))


if __name__=="__main__":
    main()
