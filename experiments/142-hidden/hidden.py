"""Check scattering and local memory, then launch 16 rings. Use python run.py 142."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from pathlib import Path

import launch
import limits


HERE = Path(__file__).resolve().parent
TRIAL = launch.TRIAL+" "+" ".join("limit_"+k for k in limits.TEST.split())
PAIR = ("pair slots X Y seen103 lag_counts common_width oriented_min rotated rotated_reflected "
        "triples_different fourths_different first_half")
SCORE = ("pair through budget first_counts first_winding first_absolute count_ticks "
         "winding_ticks absolute_ticks final_X final_Y permanent")
E = {27:F(1,2),24:F(3,8),36:F(1,2)}
A = {27:F(11,5),24:F(8,5),36:F(8,5)}


def build():
    def points(gaps):
        x = [0]
        for i in gaps[:-1]:
            x.append(x[-1]+i)
        assert x[-1]+gaps[-1]==27
        return tuple(x)
    for b in range(2,5):
        for a in range(1,b):
            c,d = 9-b,9-a
            yield f"{a}{b}{c}",27,points((c,a,d,a,b,d)),points((a,d,c,a,b,d))
    with (HERE/"masks96.csv").open() as f:
        pair = next(csv.DictReader(f))
        assert pair["pair"]=="0"
        yield "known",24,*(tuple(map(int,pair[k].split())) for k in ("a","b"))
    for label,s in (("new",(0,1,20)),("mirror",(0,1,2))):
        def decorate(base):
            return tuple(sorted((3*i+j)%36 for i in base for j in s))
        yield label,36,decorate((0,1,3,4,5,8)),decorate((0,3,4,5,7,8))


def moves(n,mask,sign):
    for t in range(n):
        yield tuple(sorted((t+sign*x)%n for x in mask))


def signature(n,x):
    return min(m for s in (-1,1) for m in moves(n,x,s))


def coverage():
    known = {}
    with (HERE/"pairs103.csv").open() as f:
        for r in csv.DictReader(f):
            if r["n"]=="27":
                name = tuple(sorted(signature(27,tuple(map(int,r[k].split()))) for k in ("X","Y")))
                known[name] = int(r["pair"])
    return known


def directed(n,x):
    def label(a,b):
        if n%2:
            return a,b
        return min((a,b),((b+n//2)%n,(a+n//2)%n))
    return Counter(label(i,j) for i in x for j in x if i!=j)


def counts(n,x,d):
    return Counter(tuple((j-i)%n for j in taps) for i in x
                   for taps in combinations(sorted(x,key=lambda j:(j-i)%n)[1:],d-1))


def feature(name,n,x,y,known):
    earlier = known.get(tuple(sorted((signature(n,x),signature(n,y)))),"") if n==27 else ""
    xc,yc = (Counter((j-i)%n for i in z for j in z) for z in (x,y))
    assert xc==yc
    lag = " ".join(str(xc[i]) for i in range(n))
    def words(m,k):
        return Counter(sum(1<<j for j in range(k) if (i+j)%n in m) for i in range(n))
    k = next((k-1 for k in range(1,n+1) if words(x,k)!=words(y,k)),n)
    def overlaps(d):
        u,v = counts(n,x,d),counts(n,y,d)
        return sum(u[entry]!=v[entry] for entry in u.keys()|v.keys())
    def readings(m,k):
        return sum(sum(1<<j for j in range(k) if (i+j)%n in m)**3 for i in range(n))
    first = next((i for i in range(1,n+1) if readings(x,i)!=readings(y,i)),"")
    chords = directed(n,x)
    close = min((chords-directed(n,t)).total() for s in (-1,1) for t in moves(n,y,s))
    return (name,n," ".join(map(str,x))," ".join(map(str,y)),earlier,lag,k,close,
            int(x in moves(n,y,1)),int(x in moves(n,y,-1)),overlaps(3),overlaps(4),first)


@lru_cache(None)
def constants(n):
    p = F(2,9) if n==27 else F(1,2)
    position = [(j+E[n])/64 for j in range(128)]
    pulse = [t**3*(10-15*t+6*t*t) for t in (min(z,2-z) for z in position)]
    mean = p*sum(pulse)/128
    variance = p*sum(v*v for v in pulse)/128-mean*mean
    return pulse,mean,variance


def initial(marks,bits):
    n = launch.L//8
    pulse,mean,var = constants(n)
    scale = -launch.D*(1+launch.GAMMA*launch.D/2)*A[n]
    def quantize(v):
        return launch.signed_root(scale*(v-mean),var,1<<bits)
    zero = [quantize(0)]*128
    one = list(map(quantize,pulse))
    values = [v for j in range(n) for v in (one if j in marks else zero)]
    unit = [1<<bits]*len(values)
    return (unit,values),(unit,[0]*len(values))


def timing(width,n,cap):
    m = 64*(width-1)
    p = F(129)*(1-F(129,6400))
    if cap>16*65536 or (1+launch.GAMMA*launch.D/2)**2*A[n]**2*F(4,3)>=p*constants(n)[2]:
        return m,0
    low,high = 0,6001
    while high-low>1:
        i = (low+high)//2
        if (1289**i<<84)<(711**i<<(2*m)):
            low = i
        else:
            high = i
    return max(m,low),1

def compare(facts,trials,patches):
    hist = defaultdict(lambda:[[0,0] for _ in range(6001)])
    for label,bits,t,j,pos,neg,*rest in patches:
        hist[label][t][0] += pos
        hist[label][t][1] += neg
    result = {row[0]:row for row in trials}
    for row in facts:
        label,n = row[:2]
        if label=="mirror":
            continue
        a,b = label+"X",label+"Y"
        if a not in result or b not in result or result[a][8]+result[b][8]:
            continue
        bound,eligible = timing(row[6],n,max(result[a][3],result[b][3]))
        x = y = 0
        times = [[],[],[]]
        for i,(c,d) in enumerate(zip(hist[a],hist[b],strict=True)):
            x += c[0]-c[1]
            y += d[0]-d[1]
            for v,ok in zip(times,(c!=d,x!=y,abs(x)!=abs(y)),strict=True):
                if ok:
                    v.append(i)
        assert x==result[a][10] and y==result[b][10]
        yield (label,bound,eligible,*(v[0] if v else "" for v in times),*map(len,times),x,y,
               int(result[a][13] and result[b][13]))


def main():
    if launch.HERE!=HERE:
        raise RuntimeError("Use python run.py 142 to stage the driver.")
    inputs = list(build())
    known = coverage()
    facts = [feature(*r,known) for r in inputs]
    launch.save("pairs",PAIR,facts)
    launch.initial = initial
    launch.CASES = {label+key:bits for label,n,x,y in inputs if label!="mirror"
                    for key,bits in (("X",x),("Y",y))}
    lengths = {label:n*8 for label,n,x,y in inputs}
    trials,controls,envelopes,layers,patches = [],[],[],[],[]
    for label in launch.CASES:
        launch.L = lengths[label[:-1]]
        launch.factors.cache_clear()
        for bits in (128,1536,2048,2560):
            control,result = launch.trajectory(label,bits)
            controls.append(control)
            if result is None:
                continue
            row,steps,states,cells = result
            winding,energy,error,ok = row[10:14]
            state = limits.State("142",label,launch.L,launch.H,launch.D,winding,energy+error,ok)
            tests = [float(v) if isinstance(v,F) else v for v in limits.tests(state)]
            trials.append((*row,*tests))
            envelopes.extend(steps)
            layers.extend(states)
            patches.extend(cells)
            print("142",label,"through certification",row[:14],flush=True)
            break
        else:
            print("142",label,"no enclosure",flush=True)
    launch.save("trials",TRIAL,trials)
    launch.save("controls",launch.CONTROL,controls)
    launch.save("states",launch.STATE,layers)
    launch.save("envelope",launch.PROFILE,envelopes)
    launch.save("patches",launch.PATCH,patches)
    launch.save("comparisons",SCORE,compare(facts,trials,patches))


if __name__=="__main__":
    main()
