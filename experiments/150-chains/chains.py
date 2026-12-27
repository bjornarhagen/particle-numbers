"""Patch open sectors to protect arbitrary orders of two spacings. Use python run.py 150."""
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import accumulate, product
from math import isqrt

import protect
import rebound as lib


Z = 2**40
H,D = F(1,16),F(1,40)
LETTERS = (13,14)
ORDERS = {"g13":(13,), "g14":(14,), "A":(13,13,14), "B":(13,14,14)}
SECTOR = ("case start a g b positive negative missing extra shifted_hits wrong_ticks final "
          "A_units D_units X_units low_units center error")
BOUND = "k m word "+protect.PROOF


def layouts():
    rings = {}
    for case,gaps in ORDERS.items():
        if len(gaps)>1:
            starts = accumulate(gaps[:-1],initial=0)
            rings[case] = sum(gaps),tuple(j+i for j in starts for i in (0,2,6))
    return rings


def ceiling(n):
    r = isqrt(n)
    return r+(r*r!=n)


def norm(x):
    return x[0]**2+x[1]**2


def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]


def sub(x,y):
    return x[0]-y[0],x[1]-y[1]


def energy(layers,lo,count):
    current,old = layers["current"],layers["old"]
    K = G = V = A = T = X = 0
    low = None
    for j in range(lo,lo+count):
        i,k = j%len(current),(j+1)%len(current)
        p,q = current[i],current[k]
        v,w = old[i],old[k]
        time = norm(sub(p,v))
        first,second = sub(q,p),sub(w,v)
        K += time
        G += dot(first,second)
        V += (Z*Z-norm(p))*(Z*Z-norm(v))
        A = max(A,norm(p),norm(q),norm(v),norm(w))
        T = max(T,time,norm(sub(q,w)))
        X = max(X,norm(first),norm(second))
        # Current polygon distance from zero in units of 2^-40, rounded down.
        r = min(norm(p),norm(q))
        if dot(p,q)<r:
            r = (p[0]*q[1]-p[1]*q[0])**2//norm(first)
        low = r if low is None else min(low,r)
    center = H*K/(2*D*D*Z*Z)+G/(2*H*Z*Z)+H*V/(4*Z**4)
    units = tuple(ceiling(v) for v in (A,T,X))
    a,t,x = (F(v,Z) for v in units)
    e = F(1,Z)
    delta = e*(2*a+e)
    error = count*H*(2*e*(t+e)/D**2+2*e*(x+e)/H**2+(2*(1+a*a)*delta+delta*delta)/4)
    return *units,isqrt(low),center,error


def crop(cells,n,lo,width):
    result = Counter()
    for (tick,site),pair in cells.items():
        offset = (site-lo)%(128*n)
        if offset<width:
            for count,sign in zip(pair,(1,-1),strict=True):
                if count:
                    result[tick,offset,sign] += count
    return result


def history(cells):
    net = [0]*6001
    for (tick,j,s),c in cells.items():
        net[tick] += s*c
    return list(accumulate(net))


def sectors():
    base = history(crop(lib.events(124,"026"),27,0,128*27))
    refs = {g:crop(lib.events(139,f"g{g}"),g,448,g*128) for g in LETTERS}
    for case,gaps in ORDERS.items():
        n = sum(gaps)
        source = 139 if len(gaps)==1 else ""
        cells = lib.events(source,case)
        layers = {r["side"]:list(zip(map(int,r["real"].split()),map(int,r["imag"].split()),strict=True))
                  for r in lib.table("states",source) if r["case"]==case}
        start = 0
        for i,g in enumerate(gaps):
            lo = 128*start+448
            piece = crop(cells,n,lo,g*128)
            ref = refs[g]
            shift = Counter({(t,(j+128)%(128*g),s):c for (t,j,s),c in ref.items()})
            positive = sum(c for (t,j,s),c in piece.items() if s==1)
            curve = history(piece)
            errors = sum(value!=base[t]-(g==13 and t>=1593)
                         for t,value in enumerate(curve))
            yield (case,start,gaps[i-1],g,gaps[(i+1)%len(gaps)],
                   positive,piece.total()-positive,(ref-piece).total(),(piece-ref).total(),
                   (piece&shift).total(),errors,curve[-1],*energy(layers,lo,128*g))
            start += g


def intervals(table):
    cost = {r[2:5]:r[-2]+r[-1] for r in table}
    for word in ("SSLL","SLSL"):
        seq = [13+(c=="L") for c in word]
        keys = [(seq[j-1],x,seq[(j+1)%4]) for j,x in enumerate(seq)]
        upper = sum(cost[key] for key in keys)
        error = {r[2:5]:r[-1] for r in table}
        print(word,"H interval",float(upper-2*sum(error[key] for key in keys)),float(upper))
    return cost


def closed_walks(cost):
    best = {}
    for origin in product(LETTERS,repeat=2):
        active = {(*origin,0):(0,"")}
        for k in range(1,33):
            following = {}
            for (a,g,m),(energy,word) in active.items():
                long = int(g==14)
                for b in LETTERS:
                    dest = g,b,m+long
                    candidate = energy+cost[a,g,b],word+"SL"[long]
                    if dest not in following or candidate>following[dest]:
                        following[dest] = candidate
            active = following
            for (a,g,m),pair in active.items():
                if (a,g)==origin and ((k,m) not in best or pair>best[k,m]):
                    best[k,m] = pair
    return best


def bounds(rows):
    cost = intervals(rows)
    lower = min(F(1,2),F(min(r[-3] for r in rows)-1,Z))
    for (k,m),(energy,word) in sorted(closed_walks(cost).items()):
        proof = protect.proof(8*(13*k+m),H,D,F(3,50),m,energy,lower)
        record = (float(x) if isinstance(x,F) and col not in {"H","lower","S1"} else x
                  for col,x in zip(protect.PROOF.split(),proof,strict=True))
        yield k,m,word,*record


def main():
    csv.field_size_limit(1_000_000)
    complete = lib.generate("150",layouts())
    valid = (complete and 1289**6000<711**6000*2**(2*(2880-301)) and
             all(int(r["peak_cap"])<=15*65536 for source in ("",139)
                 for r in lib.table("trials",source) if r["case"] in (('g13','g14') if source else ('A','B'))))
    rows = list(sectors()) if complete else []
    lib.launch.save("sectors",SECTOR,rows)
    lib.launch.save("bounds",BOUND,bounds(rows) if valid and all(r[11]==(r[3]==14) for r in rows) else [])


if __name__=="__main__":
    main()
