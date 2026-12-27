"""Limiting launch bandwidth scales in study 229."""
import csv
from fractions import Fraction as F
from math import ceil,floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
W = 2**96


def save(name,keys,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(keys.split())
        writer.writerows(rows)


def endpoints():
    path = HERE/"half.csv"
    if not path.exists():
        path = HERE.parent/"225-halforder"/"bounds.csv"
    with path.open(newline="") as stream:
        table = {r["item"]:r for r in csv.DictReader(stream) if r["cutoff"]=="64"}
    lo,hi = F(table["cost_low"]["lower"]),F(table["cost_high"]["upper"])
    assert 0<lo<=hi
    return lo*lo,hi*hi


def down(x):
    return F(floor(W*x),W)


def up(x):
    return F(ceil(W*x),W)


def log_bounds(g,k):
    z = g*k/(2-g*k)
    assert 0<z<1
    total = 2*sum(z**j/j for j in range(1,257,2))
    return total/g,(total+2*z**257/(257*(1-z*z)))/g


def thresholds(controls):
    lo,hi = endpoints()
    controls["unrestricted"] = 2<lo<=hi<4
    old = {}
    values = (F(5,4),F(4,3),F(3,2),F(2),F(4))
    for j in range(5):
        g = F(j,4)
        first = None
        prev = None
        for i,r in enumerate(values):
            tag = f"{j}_{i}"
            k = r*r/(4*(r-1)) if r<2 else F(1)
            t = max(F(1,2),1/r)
            controls["opt_"+tag] = 4*t*(1-t)*k==1
            if g*k>=1:
                assert prev is None
                old[r] = None
                yield g,r,k,"infinite","","","",""
                continue
            a,b = log_bounds(g,k) if g else (k,k)
            if first is None:
                first = r
            controls["width_"+tag] = up(b)-down(a)<F(1,10**16)
            if g:
                controls["linear_"+tag] = down(a)>k
                assert old[r] is not None
                controls["rises_"+tag] = old[r]<a
            if prev is not None:
                controls["cap_"+tag] = prev[0]>b if r<=2 else prev==(a,b)
            old[r] = b
            prev = a,b
            yield g,r,k,"finite",down(a),up(b),down(a*lo),up(b*hi)
        if j==3:
            controls["first"] = first==F(3,2)
        if j==4:
            controls["none"] = first is None


def scales(controls):
    for j in (1,2,8,32,128):
        e = F(1,j)
        target = 4*(1+e)
        r = floor(1+target/e)+1
        graph = 1+e-1
        tail = ((1+2*e)-(1+e))*(r-1)
        lower = e*(r-2)
        equal = ((1+e)-(1+e))*(r-1)
        loose = 1+e-2
        controls[f"graph_{j}"] = graph>0 and loose<=0
        controls[f"tail_{j}"] = tail>target and lower<=target and equal<=target
        yield e,r,graph,loose,target,tail,lower,equal


def main():
    tests = {}
    save("thresholds","g r k class normalized_lo normalized_hi cost_lo cost_hi",thresholds(tests))
    save("scales","epsilon derivatives graph loose target tail one_less equal_scale",scales(tests))
    save("controls","test passed",[(key,int(v)) for key,v in tests.items()])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
