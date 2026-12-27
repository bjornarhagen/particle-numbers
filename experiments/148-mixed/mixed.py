"""Mix the orientations of nearby groups. Use python run.py 148."""
from collections import Counter
from itertools import accumulate

import rebound as lib


ORDERS = {f"r{g}":((g,g),"+-") for g in range(11,19)}
ORDERS.update({"A":((13,14,14,14,14),"+++--"), "B":((13,14,14,14,14),"--+++")})
BOUNDARY = ("gap directions through positives negatives left right half_net2 "
            "boundary_misses reflection_misses reference")
TRANSFER = "case through predicted actual matches missing extra shifted wrong_turns"
CHANGE = "tick U predicted_A W_A predicted_B W_B"


def layout(gaps,signs):
    starts = list(accumulate(gaps[:-1],initial=0))
    return sum(gaps),tuple(a+i for a,s in zip(starts,signs,strict=True)
                           for i in (0,2 if s=="+" else 4,6))


def sectors():
    for g in range(11,19):
        if g==11:
            ref,marks,size,start = "g11",lib.events(139,"g11"),11,0
        else:
            ref = str(min(g,30-g))
            marks,size,start = lib.events(136,ref),30,0 if g<=15 else 30-g
        mixed = lib.events("",f"r{g}")
        def piece(data,n,s):
            found = {}
            for (t,j),pair in data.items():
                k = (j-128*s-447)%(128*n)
                if k<=g*128:
                    found[t,k] = pair
            return found
        forward = piece(marks,size,start)
        yield g,"++",forward,ref
        yield g,"--",{(t,g*128-j):pair[::-1] for (t,j),pair in forward.items()},ref
        yield g,"+-",piece(mixed,2*g,0),f"r{g}"
        yield g,"-+",piece(mixed,2*g,g),f"r{g}"


def boundaries(parts):
    for (g,directions),(field,ref) in parts.items():
        equal = directions[0]==directions[1]
        for end in (2100,6000):
            left,right = {},{}
            p = n = net2 = 0
            bad = "" if equal else 0
            for (t,j),(x,y) in field.items():
                if t>end:
                    continue
                p += x
                n += y
                net2 += (1 if j in (0,128*g) else 2)*(x-y)
                if j==0:
                    left[t] = x,y
                if j==128*g:
                    right[t] = (x,y) if equal else (y,x)
                if not equal:
                    bad += field.get((t,128*g-j))!=(y,x)
            missed = sum(left.get(t)!=right.get(t) for t in left.keys()|right.keys())
            l,r = (sum(a+b for a,b in side.values()) for side in (left,right))
            yield g,directions,end,p,n,l,r,net2,missed,bad,ref


def curve(points):
    diff = [0]*6001
    for (t,j),(p,n) in points.items():
        diff[t] += p-n
    return list(accumulate(diff))


def changes():
    base = curve(lib.events(124,"026"))
    a,b = [curve(lib.events("",name)) for name in ("A","B")]
    prev = None
    for i,u in enumerate(base):
        values = u,u-(i>=1593),a[i],u+(i>=1593),b[i]
        if values!=prev or i in (2100,6000):
            yield i,*values
            prev = values


def transfers(parts):
    for name in ("A","B"):
        gaps,signs = ORDERS[name]
        size = sum(gaps)*128
        predicted = {}
        start = 0
        for i,g in enumerate(gaps):
            sec = parts[g,signs[i]+signs[(i+1)%len(signs)]][0]
            for (t,j),pair in sec.items():
                if j==128*g:
                    continue
                key = t,(447+128*start+j)%size
                assert key not in predicted
                predicted[key] = pair
            start += g
        actual = lib.events("",name)
        x,y = curve(predicted),curve(actual)
        for end in (2100,6000):
            def count(cells,shift=0):
                return Counter({(t,(j+shift)%size,s):z for (t,j),v in cells.items()
                                if t<=end for s,z in enumerate(v) if z})
            a,b,c = count(predicted),count(actual),count(predicted,128)
            misses = sum(x[t]!=y[t] for t in range(end+1))
            yield name,end,a.total(),b.total(),(a&b).total(),(a-b).total(),(b-a).total(),(c&b).total(),misses


def main():
    rings = {name:layout(*config) for name,config in ORDERS.items()}
    ready = lib.generate("148",rings)
    if ready:
        parts = {(g,k):(field,ref) for g,k,field,ref in sectors()}
    lib.launch.save("boundaries",BOUNDARY,boundaries(parts) if ready else [])
    lib.launch.save("transfers",TRANSFER,transfers(parts) if ready else [])
    lib.launch.save("changes",CHANGE,changes() if ready else [])


if __name__=="__main__":
    main()
