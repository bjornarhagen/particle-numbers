"""Compute and assemble verified local wave responses. Run python run.py 120."""
from collections import defaultdict
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
from typing import NamedTuple

import launch
import protect


HERE = Path(__file__).resolve().parent
GROUPS = {"B":(0,6,13,16),"T":(6,13,16),"U":(0,6,13),"V":(0,6,16),"Z":(0,13,16)}
GAMMA = F(3,50)
UNIT = 1<<40
TRIAL = ("case q n gap side marks bits ticks peak_cap safe_bits candidates positive negative "
         "unresolved last_tick winding energy error slot_energy slot_error certified "+protect.PROOF)
CLASSES = "family n turns certified "+protect.PROOF
CONTROL = "case bits tick safe_bits first_defect stop"


class Job(NamedTuple):
    name: str
    q: int
    marks: tuple
    n: int = 209
    gap: int = 0
    side: str = "-"

    @property
    def h(self):
        return F(1,self.q)

    @property
    def d(self):
        return F(2,5*self.q)

    @property
    def end(self):
        return 375*self.q


class Bound(NamedTuple):
    winding: int
    minimum: F
    upper: F
    slot: F
    background: tuple


def read(name):
    with (HERE/(name+"117.csv")).open() as f:
        yield from csv.DictReader(f)


def select():
    d = {int(row["block"]):F(row["d"]) for row in read("blocks")}
    by_gap = defaultdict(list)
    for row in read("trials"):
        if row["kind"]=="compress" and 27<=int(row["g"])<=48:
            by_gap[int(row["g"])].append(row)
    assert sorted(by_gap)==[27,28,29,30,31,32,34,36,40,48]
    for gap,rows in sorted(by_gap.items()):
        if not all(int(r["resolved"]) and int(r["last_tick"])*d[int(r["block"])]<=120
                   and F(r["late_edge"])>=F(".7") for r in rows):
            continue
        answers = [{int(r["turns"]) for r in rows if r["side"]==s} for s in "XY"]
        if all(len(a)==1 for a in answers):
            for side,expected,actual in zip("XY",(3,-3),answers):
                if expected not in actual:
                    return gap,side
    return 27,"X"


def jobs():
    gap,side = select()
    group = GROUPS["B"] if side=="X" else (0,3,10,16)
    marks = tuple(s+j for s in (0,gap,2*gap+1) for j in group)
    return ([Job(k,8,v) for k,v in GROUPS.items()]+[Job("fine",16,GROUPS["B"]),
            Job("close",8,marks,2*gap+210,gap,side)])


def initial(job,bits):
    m = 4*job.q
    pulse = []
    for i in range(m):
        x = F(min(2*i+1,2*m-2*i-1),m)
        pulse.append(x**3*(10-15*x+6*x*x))
    p = F(3,40)
    mean = p*sum(pulse)/m
    var = p*sum(x*x for x in pulse)/m-mean*mean
    factor = -job.d*(1+job.d*GAMMA/2)*F(6,5)
    def older(x):
        return launch.signed_root((x-mean)*factor,var,1<<bits)
    samples = [older(x) for x in pulse]
    old = [older(0)]*(m*job.n)
    for j in job.marks:
        old[(j+96)*m:(j+97)*m] = samples
    ones = [1<<bits]*len(old)
    return (ones,old),(ones,[0]*len(old))


def advance(job,t,older,now,p0,p,p2):
    # Only evaluate one vertex outside the (expanding) support of all launch marks.
    a,c = older
    x,y = now
    m,r,s,k,z = (6730,640,3994,10,4006) if job.q==8 else (13445,1280,7994,5,8006)
    shift = 2*p
    s >>= p0-p
    z <<= p-p2
    bias = z//2
    peak = x[0]**2+y[0]**2
    def uniform(w,b):
        return ((m+2*r)*w-s*b+((-k*peak*w)>>shift)+bias)//z
    n = len(x)
    X = [uniform(x[0],a[0])]*n
    Y = [uniform(y[0],c[0])]*n
    left = 96*4*job.q-t-1
    assert left>1
    for i in range(left,n-left):
        u,v = x[i],y[i]
        sq = u*u+v*v
        if sq>peak:
            peak = sq
        w = -k*sq
        rx = m*u+r*(x[i-1]+x[i+1])-s*a[i]+bias
        ry = m*v+r*(y[i-1]+y[i+1])-s*c[i]+bias
        X[i] = (rx+((w*u)>>shift))//z
        Y[i] = (ry+((w*v)>>shift))//z
    return (X,Y),1-((-peak)>>(shift-16))


def power(q,bits,i):
    return bits if bits==128 else bits-max(i,0)*2//q


def strength(q,i):
    return 6 if i<50*q else 4 if i<100*q else 2


@lru_cache(None)
def scales(job,lam):
    d,h = job.d,job.h
    a = 1-(d/h)**2-d*d*lam/4
    U2 = F(1,lam)+d*d/(4*a)
    grow = launch.sqrt_up(UNIT**2*d*d*U2/a)
    position = launch.sqrt_up(UNIT**2*2*U2/h)
    forcing = launch.sqrt_up((1+GAMMA*d/2)**2*job.n/(a*d*d))
    change = launch.sqrt_up(UNIT**2*(1+d*d/(2*a)))
    return grow,position,forcing,change


def seal(job,older,now):
    n = job.n
    m = 4*job.q
    for layer in (older,now):
        assert len(layer)==n*m and len(set(layer[-2*m:]+layer[:2*m]))==1
    w,lower,H,error = protect.box(4*n,job.h,job.d,older,now)
    _,_,slot,allowance = protect.box(4,job.h,job.d,older[:m],now[:m])
    box = Bound(w,lower,H+error,slot+allowance,(older[0],now[0]))
    decision = protect.proof(4*n,job.h,job.d,GAMMA,w,H+error,lower)
    return box,(w,H,error,slot,allowance,int(lower>0 and any(decision[-2:])),*decision)


def trajectory(job,bits):
    q = job.q
    older,now = initial(job,bits)
    coarse = launch.coarse(now,bits)
    R = launch.sqrt_up(F(job.n)/(2*job.d**2))
    profile,cells = [],[]
    reason,least,defect = "success",bits,0
    for t in range(job.end+1):
        p0,p,p2 = (power(q,bits,i) for i in (t-1,t,t+1))
        lam = strength(q,t)
        if strength(q,t-1)!=lam:
            R = -((-R*scales(job,lam+2)[3])>>40)
        growth,position,forcing,_ = scales(job,lam)
        safe = p+40-(R*position-1).bit_length()
        least = min(least,safe)
        if safe<80:
            reason = "precision"
            break
        if t==job.end:
            break
        nxt,cap = advance(job,t,older,now,p0,p,p2)
        if cap>=256<<16:
            reason = "amplitude"
            break
        if not t:
            d = 4006 if q==8 else 8006
            defect = max(abs(d*x+(d-12)*y) for x,y in zip(nxt[1],older[1]))
        B = max((lam+1)<<16,3*cap-((lam+1)<<16))
        R = -((-R*((1<<56)+growth*B))>>(56+p-p2))+forcing
        if bits>128:
            following = launch.coarse(nxt,p2)
            candidates,chord = launch.candidates(coarse,following)
            profile.append((job.name,bits,t,cap,R.bit_length(),safe,chord))
            for j,points in candidates:
                cells.append((job.name,bits,t+1,j,*launch.classify(points),
                              *(v for point in points for v in point)))
            coarse = following
        older,now = now,nxt
        if bits>128 and (t+1)%1000==0:
            print("120",job.name,bits,t+1,"minimum safe bits",least,flush=True)
    control = (job.name,bits,t,least,defect,reason)
    if bits==128 or reason!="success":
        return control,None
    b,u = launch.nearest(older,p0),launch.nearest(now,p)
    box,summary = seal(job,b,u)
    counts = [sum(row[k] for row in cells) for k in (4,5,6)]
    last = max((row[2] for row in cells if row[4] or row[5]),default=0)
    peak = max(row[3] for row in profile)
    info = (job.name,q,job.n,job.gap,job.side," ".join(map(str,job.marks)),
            bits,t,peak,least,len(cells),*counts,last,*summary)
    states = [(job.name,label,*(" ".join(map(str,c)) for c in zip(*layer)))
              for label,layer in (("old",b),("current",u))]
    return control,(info,profile,states,cells,box)


def compute(job):
    attempts = []
    for bits in (128,1152,1664,2176):
        control,result = trajectory(job,bits)
        attempts.append(control)
        if result is not None or control[-1]=="amplitude":
            return attempts,result
    return attempts,None


def class_row(name,q,n,m,energy,minimum):
    proof = protect.proof(4*n,F(1,q),F(2,5*q),GAMMA,m,energy,minimum)
    return (name,n,m,int(minimum>0 and any(proof[-2:])),*proof)


def assemblies(boxes,compressed):
    for name,labels,q in (("base",["B"],8),("fine",["fine"],16),("mixed",list(GROUPS),8)):
        if any(k not in boxes for k in labels):
            continue
        parts = [boxes[k] for k in labels]
        assert len({(p.background,p.slot) for p in parts})==1
        turns = {s*p.winding for p in parts for s in (1,-1)}
        sums = sorted({abs(sum(m)) for m in product(turns,repeat=3)})
        lower = min(p.minimum for p in parts)
        H = 3*max(p.upper for p in parts)
        for n in range(627,1393):
            energy = H+(n-627)*parts[0].slot
            for m in sums:
                yield class_row(name,q,n,m,energy,lower)
    if "B" in boxes and "T" in boxes:
        b,t = boxes["B"],boxes["T"]
        assert (b.background,b.slot)==(t.background,t.slot)
        yield class_row("compound",8,1257,3*(b.winding-t.winding),
                        3*(b.upper+t.upper+b.slot),min(b.minimum,t.minimum))
    if "close" in boxes:
        z = boxes["close"]
        yield class_row("close",8,1344,z.winding,z.upper+(1344-compressed.n)*z.slot,z.minimum)


def main():
    job_list = jobs()
    controls,rows,profiles,states,cells = [],[],[],[],[]
    boxes = {}
    for job in job_list:
        attempts,result = compute(job)
        controls.extend(attempts)
        if result is not None:
            row,profile,layers,patches,box = result
            rows.append(row)
            profiles.extend(profile)
            states.extend(layers)
            cells.extend(patches)
            boxes[job.name] = box
        print("120",job.name,"completed",attempts[-1][-1],flush=True)
    def save(name,header,records):
        with (HERE/(name+".csv")).open("w",newline="") as f:
            out = csv.writer(f,lineterminator="\n")
            out.writerow(header.split())
            for r in records:
                assert len(r)==len(header.split())
                out.writerow(r)
    save("controls",CONTROL,controls)
    save("trials",TRIAL,rows)
    save("envelope",launch.PROFILE,profiles)
    save("states",launch.STATE,states)
    save("patches",launch.PATCH,cells)
    save("classes",CLASSES,([float(v) if isinstance(v,F) else v for v in r]
                           for r in assemblies(boxes,job_list[-1])))


if __name__=="__main__":
    main()
