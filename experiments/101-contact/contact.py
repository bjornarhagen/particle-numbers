"""Predict the first response of a raw slot mask. Run python run.py 101."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
import ctypes as C
from itertools import combinations, product
import os
from pathlib import Path
import subprocess

import numpy as np


HERE = Path(__file__).resolve().parent
GAMMA = .08
FACTORS = (3,5,7)
GRID = (16,32,64,128)
SETTINGS = [(D,1) for D in (.0625,.125,.25,.5,1.)] + [(D,2) for D in (.125,.5,1.)]
PATTERNS = ("id family p q ell n marks X Y word folded w triple K first_half "
            "first_half_mirror lap_equal r Kr")
READINGS = ("id side D eps mode cells h dt at0 direct0 radial0 mid direct_mid radial_mid "
            "end direct radial late direct_late radial_late error charge")
TESTS = ("id D eps probe width K scale expected damped at0 mid grid16 grid32 grid64 grid128 "
         "step direct radial error precursor mid_error mesh clock relative fine coarse")


def pack(items):
    return " ".join(map(str,items))


def counts(n,a):
    return tuple(sum((j+k)%n in a for j in a) for k in range(n))


def masks():
    for ell in FACTORS:
        n = 9*ell
        yield ("sparse",3,3,ell,n,*(sorted([0,6,12,*range(k,n,9)]) for k in (1,7)))
    for p,q,ell in product(FACTORS,repeat=3):
        n = p*q*ell
        common = list(range(0,2*p*q,2*p))
        b = [k for k in range(n)
             if (k//p%q in range(0,q-1,2) and k%p>0) or
                (k//p%q==q-2 and k%p%2)]
        yield ("main",p,q,ell,n,sorted(common+b),sorted(common+[(k+p)%n for k in b]))
    for n in (15,16):
        groups = defaultdict(list)
        for tail in combinations(range(1,n),5):
            a = (0,*tail)
            if a==min(tuple(sorted((s*(j-i))%n for j in a)) for i in a for s in (1,-1)):
                groups[counts(n,a)].append(a)
        for a,b in sorted(pair for row in groups.values() for pair in combinations(row,2)):
            yield "holdout",0,0,0,n,a,b


def words(n,a,t,fold):
    s = "".join("1" if j in a else "0" for j in range(n))*2
    windows = (s[j:j+t] for j in range(n))
    return Counter(min(u,u[::-1]) if fold else u for u in windows)


def memory(n,a,t,base):
    # Horner evaluation of all t-slot words, in the direction of 99.
    b = [int(i in a) for i in range(n)]
    y = [0]*n
    for _ in range(t):
        y = [v+base*u for v,u in zip(b,y[-1:]+y[:-1],strict=True)]
    return sum(v**3 for v in y)


def geometry(i,kind,p,q,ell,n,a,b):
    a,b = set(a),set(b)
    assert counts(n,a)==counts(n,b)
    def row(s):
        def triple(u,j):
            return sum((k+j)%n in u and (k+s)%n in u for k in u)
        return [triple(a,j)-triple(b,j) for j in range(1,s)]
    w = next(s for s in range(2,n) if any(row(s)))
    coeff = row(w)
    def separation(fold):
        return next(t for t in range(1,n+1) if words(n,a,t,fold)!=words(n,b,t,fold))
    first, folded = separation(False),separation(True)
    assert first==w+1
    K = sum(coeff)
    # Multiply the raw half-gain gap by 2^(3w). This is an integer.
    half,mirror = [6*sum(c << (w+j) for j,c in enumerate(v,1))
                   for v in (coeff,coeff[::-1])]
    # Each output coefficient counts at most n choices of location and
    # n² choices of two delays. The third is fixed. No carry in this base.
    base = n**3+1
    equal = int(memory(n,a,n,base)==memory(n,b,n,base))
    r = next((s for s in range(w+1,n) if sum(row(s))),n//2) if K==0 else 0
    Kr = sum(row(r)) if r else 0
    assert kind=="holdout" or equal
    if kind=="sparse":
        assert (w,K)==(6,1)
    if kind=="main":
        assert (w,K)==(2*p,p-1)
    data = (i,kind,p,q,ell,n,len(a),pack(sorted(a)),pack(sorted(b)),first,folded,w,
            pack(coeff),K,half,mirror,equal,r,Kr)
    return dict(zip(PATTERNS.split(),data,strict=True))


def compile_kernel():
    lib = HERE/"contact.so"
    subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-fPIC","-shared",
                    "-ffp-contract=off",str(HERE/"contact.cpp"),"-o",str(lib)],check=True)
    f = C.CDLL(str(lib)).contact
    i,d,p = C.c_int,C.c_double,C.c_void_p
    f.argtypes = [i,i,p,i,d,d,d,p,p]
    f.restype = i
    return f


def configs(D,e):
    yield from (("base",q) for q in GRID)
    yield "step",64
    if e==1 and D in (.0625,.125,1.):
        for mode in ("mirror","reverse","linear"):
            yield mode,64


def measure(f,g,side,D,e,mode,q):
    n,w,r = g["n"],g["w"],g["r"]
    bits = np.zeros(n)
    bits[list(map(int,g[side].split()))] = 1
    if mode=="mirror":
        bits = bits[::-1]
    if mode=="reverse":
        e = -e
    h = D/q
    dt = h/(4 if mode=="step" else 2)
    speed = np.repeat(e*(bits-g["marks"]/n),q)
    assert speed.flags.c_contiguous and abs(speed.mean()) < 1e-14
    offsets = [w-1,w-.5,w]+([r] if r else [])
    ticks = np.array([int(t*D/(2*dt)) for t in offsets],dtype=np.int32)
    assert all(ticks*dt==np.array(offsets)*D/2)
    readings = np.full(len(ticks)*3+2,np.nan)
    status = f(speed.size,len(ticks),ticks.ctypes.data,int(mode=="linear"),h,dt,GAMMA,
               speed.ctypes.data,readings.ctypes.data)
    if status or not np.isfinite(readings).all():
        raise ArithmeticError((g["id"],side,D,e,mode,q,status))
    v = (*readings[:-2],*(() if r else ("","","")),*readings[-2:])
    return (g["id"],side,D,e,mode,q,h,dt,*v)


def classify(a,b,c,threshold):
    def sign(x):
        return "tie" if abs(x)<=threshold else ("+" if x>0 else "-")
    return sign(a) if sign(a)==sign(b)==sign(c) else "unresolved"


def test(g,D,e,data,late):
    def delta(j,q=128,mode="base"):
        a,b = [data[side,mode,q][j] for side in "XY"]
        return a-b
    w,K = (g["r"],g["Kr"]) if late else (g["w"],g["K"])
    S = e**3*D**5/(640*g["n"])
    L = S*max(1,abs(K))
    expected = -K*S
    damped = expected*(1-GAMMA*D*(3*w/4-1/6))
    key = "late" if late else "end"
    gs = [delta(key,q) for q in GRID]
    short = delta(key,64,"step")
    err = abs(gs[-1]-expected)/L
    start = middle = precursor = half = ""
    if not late:
        start,middle = delta("at0"),delta("mid")
        precursor,half = abs(start)/L,abs(middle-expected/32)/L
    force = [delta(k+("_late" if late else "")) for k in ("direct","radial")]
    return (g["id"],D,e,key,w,K,S,expected,damped,start,middle,*gs,short,*force,
            err,precursor,half,abs(gs[-1]-gs[-2])/L,abs(gs[-2]-short)/L,
            *(classify(*gs[-2:],short,z) for z in (S/4,1e-12,1e-10)))


def main():
    cases = [geometry(i,*args) for i,args in enumerate(masks())]
    assert len(cases)==92 and sum(g["K"]==0 for g in cases)==7
    with ExitStack() as stack:
        def table(name,header):
            file = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            writer = csv.writer(file,lineterminator="\n")
            writer.writerow(header.split())
            return writer
        patterns = table("patterns",PATTERNS)
        patterns.writerows(g.values() for g in cases)
        records = table("readings",READINGS)
        tests = table("tests",TESTS)
        workers = min(4,max(1,int(os.environ.get("WORKERS","2"))))
        kernel = compile_kernel()
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))
        total = 0
        for g in cases:
            for D,e in SETTINGS:
                jobs = [(side,mode,q) for mode,q in configs(D,e) for side in "XY"]
                # Put long runs first within each batch. Keep output in canonical order.
                tasks = {k:pool.submit(measure,kernel,g,k[0],D,e,k[1],k[2])
                         for k in sorted(jobs,key=lambda k:-k[2])}
                data = {}
                for job in jobs:
                    row = tasks[job].result()
                    data[job] = dict(zip(READINGS.split(),row,strict=True))
                    records.writerow(row)
                    total += 1
                tests.writerow(test(g,D,e,data,False))
                if g["r"]:
                    tests.writerow(test(g,D,e,data,True))
            if (g["id"]+1)%5==0 or g is cases[-1]:
                print(g["id"]+1,"pairs,",total,"launches",flush=True)
        assert total==9016


if __name__=="__main__":
    main()
