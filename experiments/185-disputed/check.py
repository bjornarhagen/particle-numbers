"""Pointwise checks. Use --replay for all ten independent histories and full exclusions."""
from collections import defaultdict
import csv
from fractions import Fraction as Q
import importlib.util
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
path = HERE.parent/"176-edge"/"check.py"
if not path.is_file():
    path = HERE/"check176.py"
spec = importlib.util.spec_from_file_location("check176", path)
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)
# This private instance supplies 176's rational launch, corner-extrema and
# Bernstein routines. Give them 256-bit data with a 2^(-72) error allowance.
S = ref.S = 2**256
X = ref.X = 2**184
CASES = [*range(107,115),121,122]


def table(name):
    file = HERE/(name+".csv")
    if not file.is_file():
        file = {"sweep165": HERE.parent/"165-fold"/"sweep.csv",
                "search176": HERE.parent/"176-edge"/"search.csv"}[name]
    with file.open(newline="") as f:
        return list(csv.DictReader(f))


def grouped(name):
    entries = defaultdict(list)
    for r in table(name):
        entries[int(r["id"])].append(tuple(map(int, list(r.values())[1:])))
    assert list(entries)==CASES
    return entries


def trace_check(trace):
    assert len(trace)==1941
    unit, product = 2**64, 2**64
    for j,(t,m,f,p) in enumerate(trace):
        assert j==t and 1<=m<=2**20
        k = Q(max(6,3*Q(m,65536)-6),160)
        assert k< Q(1,2)
        value = (1+k)/(1-k)*unit**2
        assert (f-1)**2<value<=f**2
        assert p==product<=2**224
        product = (p*f+unit-1)//unit
    assert 3*2**160*(500+1940*1500)<X
    assert 3*2**160*500>2**56
    assert 8*X*S+X*X<S*S//65536


def next_layer(old, now):
    result = []
    sq = S*S
    for x,b,l,r in zip(now,old,now[-1:]+now[:-1],now[1:]+now[:1],strict=True):
        factor = 13445*sq-5*(x[0]**2+x[1]**2)
        def step(j):
            linear = 1280*(l[j]+r[j])-7994*b[j]
            return (factor*x[j]+sq*(linear+4003))//(8006*sq)
        result.append((step(0),step(1)))
    return result


def replay(q,trace,vertices):
    previous,current = ref.initial(q)
    for t,cap,_,_ in trace:
        power = max(a*a+b*b for a,b,*_ in current)
        assert (cap-2)*S**2<power*65536<=(cap-1)*S**2
        if t>=1780:
            for j in range(2890,3011):
                node = t,j
                v = current[j]
                assert vertices.setdefault(node,v)==v
        if t!=1940:
            previous,current = current,next_layer(previous,current)


def window(data,cells,full):
    assert len(cells)==160
    for i,(tick,empty,part,bad) in enumerate(cells,1781):
        assert i==tick and bad==0 and part+empty==120
        assert part==int(i in (1848,1849,1879))
        if full:
            for j in range(2890,3010):
                corners = ref.points(data,tick,j)
                if (i,j) in ref.WINDOW:
                    l,h = ref.WINDOW[i,j]
                    ref.empty(corners,0,l)
                    ref.empty(corners,h,256)
                else:
                    ref.empty(corners,0,256)


def side(vertices,relative):
    a,b,c,d = vertices
    n,m = relative.numerator,relative.denominator
    assert 0<=n<=m
    left = ref.rect(ref.interpolate(a,c,n,m),m*X)
    right = ref.rect(ref.interpolate(b,d,n,m),m*X)
    lo,hi = ref.values(ref.det,left,right)
    return int(lo>0)-int(hi<0)


def timing(nodes,delta,r,details):
    margin = Q(1,S)
    assert abs(delta)>margin
    pair = int(delta>0)
    assert int(r["predicted_pair"])==int(r["seen_pair"])==pair
    assert all(int(r[k])==1 for k in ("disk","tangent_free_growth","geometry","clear","times"))
    a,b = ref.rect(nodes[1848,2938],X),ref.rect(nodes[1848,2939],X)
    lo,hi = ref.values(ref.det,a,b)
    assert (Q(lo,S*S),Q(hi,S*S))==(Q(r["Dlo"]),Q(r["Dhi"]))
    assert lo>0 if pair else hi<0
    spans = {}
    for (t,j),(l,h) in ref.WINDOW.items():
        pts = ref.points(nodes,t,j)
        sign = -1 if t==1849 else 1
        assert min(ref.bounds(pts,sign,l,h))>0
        start,end = Q(l,256),Q(h,256)
        if l:
            assert side(pts,start)==-1
        if h<256:
            assert side(pts,end)==sign
        label = {1848:"gain",1849:"loss",1879:"later"}[t]
        s,u = r[label+"_lo"],r[label+"_hi"]
        if t!=1879 and not pair:
            assert not s and not u
            continue
        s,u = Q(s),Q(u)
        spans[label] = s,u
        assert t-1+start<=s<u<=t-1+end and u-s<=Q(1,2**38)
        assert side(pts,s-t+1)==-sign and side(pts,u-t+1)==sign
    if pair:
        x,y = spans["gain"]
        z,w = spans["loss"]
        assert y<=1848<=z
        lower,upper = (z-y)/(delta+margin),(w-x)/(delta-margin)
        assert (lower,upper)==(Q(r["ratio_lo"]),Q(r["ratio_hi"]))
        assert int(r["slope"])==int(4400<lower<=upper<4420)
        assert int(r["overestimate"])==int(w-x<Q(1,1000))
    else:
        assert not any(r[k] for k in ("ratio_lo","ratio_hi","slope","overestimate"))
    if details:
        print("row",r["id"],"delta",float(delta),"D",float(Q(lo,S*S)),"pair",pair,
              (float(lower),float(upper)) if pair else "")


def run(full,details):
    origin = {int(r["id"]):r for r in table("sweep165")}
    center = Q(table("search176")[-1]["q"])
    traces,values,cells = [grouped(tag) for tag in ("trace","nodes","cells")]
    for i,r in zip(CASES,table("probes"),strict=True):
        assert int(r["id"])==i
        assert [r[x] for x in ("q","driver165_gain","driver165_loss")]==[
            origin[i][x] for x in ("q","positive","negative")]
        q = Q(r["q"])
        trace_check(traces[i])
        nodes = {(t,j):(x,y) for t,j,x,y in values[i]}
        assert len(nodes)==len(values[i])==10
        timing(nodes,q-center,r,details)
        if full:
            replay(q,traces[i],nodes)
        window(nodes,cells[i],full)
    print("185 verified probes", "and all cells from launch" if full else "conditional on stored traces")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run("--replay" in sys.argv,"--details" in sys.argv)
