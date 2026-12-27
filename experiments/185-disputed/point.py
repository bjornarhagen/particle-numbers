"""Resolve individual near-edge gains. Generate with python run.py 185."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

import edge


HERE = Path(__file__).resolve().parent
S = 1 << 256
ERR = S >> 72
U = 1 << 64
TARGET = F(1, 2**38)
HEADER = ("id q predicted_pair seen_pair driver165_gain driver165_loss Dlo Dhi "
          "disk tangent_free_growth geometry clear times gain_lo gain_hi loss_lo loss_hi "
          "later_lo later_hi ratio_lo ratio_hi slope overestimate")


def read(name):
    with (HERE/(name+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def trajectory(q):
    old, now = (layer[:2] for layer in edge.launch(q, 256))
    length = len(now[0])
    growth = U
    nodes, trace = {}, []
    for t in range(1941):
        x,y = now
        if t>=1780:
            for j in range(2890,3011):
                nodes[t,j] = x[j],y[j]
        peak = max(a*a+b*b for a,b in zip(x,y))
        disk = 1-((-peak) >> (512-16))
        bound = max(6*65536, 3*disk-6*65536)
        bot = 160*65536-bound
        assert bot>0
        rate = 1+isqrt(((160*65536+bound)*U**2-1)//bot)
        trace.append((t,disk,rate,growth))
        if t==1940:
            break
        growth = (growth*rate+U-1)//U
        a,b = old
        u,v = [0]*length,[0]*length
        for j in range(length):
            k = j+1 if j+1<length else 0
            p,r = x[j],y[j]
            nonlinear = -5*(p*p+r*r)
            real = 13445*p+1280*(x[j-1]+x[k])-7994*a[j]
            imag = 13445*r+1280*(y[j-1]+y[k])-7994*b[j]
            u[j] = (real+((nonlinear*p) >> 512)+4003)//8006
            v[j] = (imag+((nonlinear*r) >> 512)+4003)//8006
        old,now = now,(u,v)
    return nodes,trace


def corners(data,t,j):
    return [edge.box(data[u,k],ERR) for u in (t-1,t) for k in (j,j+1)]


def count(data):
    for n in range(1781,1941):
        tested = skipped = failures = 0
        for j in range(2890,3010):
            cell = corners(data,n,j)
            if (n,j) in edge.STRIPS:
                a,b,_ = edge.STRIPS[n,j]
                safe = edge.exclude(cell,0,a) and edge.exclude(cell,b,256)
                skipped += int(safe)
            else:
                safe = edge.exclude(cell,0,256)
                tested += int(safe)
            failures += int(not safe)
        yield n,tested,skipped,failures


def possible(cell,t):
    a,b = edge.segments(cell,t.numerator,t.numerator,t.denominator)
    return edge.det(a,b)


def time_bracket(cell,l,r,sign):
    def side(t):
        a,b = possible(cell,t)
        return sign*((a>0)-(b<0))
    if side(l)!=-1 or side(r)!=1:
        return None
    while r-l>TARGET:
        m = (l+r)/2
        label = side(m)
        if label<0:
            l = m
        elif label>0:
            r = m
        else:
            a,b = (l+m)/2,(m+r)/2
            if side(a)!=-1 or side(b)!=1:
                return None
            l,r = a,b
    return l,r


def probe(row,center,nodes,trace,cells):
    delta = F(row["q"])-center
    radius = F(1,S)
    assert abs(delta)>radius
    a = edge.box(nodes[1848,2938],ERR)
    b = edge.box(nodes[1848,2939],ERR)
    low,high = edge.det(a,b)
    label = 1 if low>0 else 0 if high<0 else ""
    safe = label!=""
    intervals = []
    for (t,j),(left,right,sign) in edge.STRIPS.items():
        cell = corners(nodes,t,j)
        # Only signs are used. The positive divisor in 176's strip
        # routine does not affect these tests in our 256-bit units.
        safe &= min(edge.strip(cell,left,right,sign))>0
        l,r = F(left,256),F(right,256)
        if left:
            safe &= possible(cell,l)[1]<0
        if right<256:
            x,y = possible(cell,r)
            safe &= x>0 if sign>0 else y<0
        answer = None
        if label==1 or t==1879:
            span = time_bracket(cell,l,r,sign)
            if span:
                answer = tuple(q+t-1 for q in span)
        intervals.append(answer)
    times = intervals[2] is not None and (label==0 or all(intervals))
    ratios = ("","")
    slope = over = ""
    if label==1 and delta>0 and times:
        gain,loss,_ = intervals
        width = loss[0]-gain[1],loss[1]-gain[0]
        ratios = width[0]/(delta+radius),width[1]/(delta-radius)
        slope = int(4400<ratios[0]<=ratios[1]<4420)
        over = int(1000*width[1]<1)
    flat = [x for span in intervals for x in (span or ("",""))]
    return (row["id"],row["q"],int(delta>0),label,row["positive"],row["negative"],
            F(low,S*S),F(high,S*S),int(max(m for t,m,u,v in trace)<=16*65536),
            int(trace[-1][-1]<=2**160*U),int(safe),int(not any(v[-1] for v in cells)),
            int(times),*flat,*ratios,slope,over)


def main():
    center = F(read("search176")[-1]["q"])
    cost = 3*2**160*(500+1455*2000)
    assert cost<ERR and cost>2**(128-72)
    probes,steps,corners_out,counts = [],[],[],[]
    for row in read("sweep165"):
        i = int(row["id"])
        if i not in (*range(107,115),121,122):
            continue
        nodes,trace = trajectory(F(row["q"]))
        cells = list(count(nodes))
        record = probe(row,center,nodes,trace,cells)
        probes.append(record)
        counts.extend((i,*v) for v in cells)
        steps.extend((i,*v) for v in trace)
        corners_out.extend((i,*k,*nodes[k]) for k in edge.CORNERS)
        print("185 row",i,"pair",record[3],flush=True)
    assert len(probes)==10
    edge.save("probes",HEADER,probes)
    edge.save("trace","id tick disk16 factor64 growth64",steps)
    edge.save("nodes","id tick site real imaginary",corners_out)
    edge.save("cells","id tick empty remainder unresolved",counts)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
