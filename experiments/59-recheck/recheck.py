"""Check disappearance, return and counting with bilinear cells and a nine-point stencil."""
from contextlib import ExitStack
import csv
import ctypes as ct
from itertools import groupby
import math
import os
from pathlib import Path
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
DR = 1/96
CAP = 256
GRIDS = [("main",1/8,1/16,24,68), ("time",1/8,1/32,14,76), ("fine",1/16,1/32,14,48)]
LAUNCHES = [(-1,.50,.50,0), (-1,.75,.75,0), (-1,.75,.75,.25), (-1,.76,.74,.25),
            (-1,.75,.75,12), (-1,.75,.75,18),
            (1,.97,.97,0), (1,.97,.97,.25), (1,.972,.968,.25)]


def solver():
    path = HERE/"confirm.so"
    subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-ffp-contract=off",
                    "-shared","-fPIC",str(HERE/"confirm.cpp"),"-o",str(path)],check=True)
    lib = ct.CDLL(str(path))
    p,d,i = ct.c_void_p,ct.c_double,ct.c_int
    lib.prepare.argtypes = [p,p,i,d,d,i,d,d,d,p,d]
    lib.propagate.argtypes = [p,p,i,d,d,i]
    lib.measure.argtypes = [p,p,i,d,i,i,p,p]
    lib.prepare.restype = lib.propagate.restype = lib.measure.restype = None
    return lib


def radial():
    """Solve for g=f/r in conservative form, with a regular center."""
    j = np.arange(round(576/DR),dtype=float)
    r = DR*(j+.5)
    g = (2+r*r)**(-.5)
    g[-1] = (1-.5/r[-1]**2)/r[-1]
    k = j[:-1]
    volume = ((k+1)**4-k**4)/4
    left,right = k**3/volume,(k+1)**3/volume
    for _ in range(20):
        t = g[:-1]
        source = right*np.diff(g) + DR**2*t*(1-(r[:-1]*t)**2)
        source[1:] -= left[1:]*np.diff(t)
        if max(abs(source.min()),abs(source.max())) < 2e-15:
            assert .58<g[0]<.59 and np.min(g)>0 and np.diff(r*g).min()>-1e-9
            return g
        diagonal = left+right+DR**2*(3*(r[:-1]*t)**2-1)
        # Eliminate the outer points first. The inner face has zero area.
        a,b,c,y = (v.tolist() for v in (left,diagonal,right,source))
        for i in range(len(b)-2,-1,-1):
            z=c[i]/b[i+1]
            b[i]-=z*a[i+1]
            y[i]+=z*y[i+1]
        y[0]/=b[0]
        for i in range(1,len(b)):
            y[i]=(y[i]+a[i]*y[i-1])/b[i]
        t+=y
    raise ArithmeticError("Profile residual too large")


def contour(values, step):
    angle,peak,low,side = values
    valid = abs(angle-round(angle))<1e-8 and peak<.85*math.pi and low>.01
    return (round(angle) if valid else None), peak, low, (side if step else None)


def stretches(rows, condition):
    for yes,chunk in groupby(rows,condition):
        if yes:
            part=list(chunk)
            yield part[0]["t"],part[-1]["t"]


def verdict(rows, dt):
    pairs = [r for r in rows if r["state"]=="pair"]
    first = next((r["t"] for r in pairs if r["far"]<1),None)
    empty = stop = back = edge = opening = peak = None
    sustained = 0
    if first is not None:
        after = [r for r in rows if r["t"]>first]
        for a,b in stretches(after,lambda r:r["slab"]>.03 and r["state"]=="clear"):
            if b-a+dt>=.25:
                empty,stop=a-dt,b
                break
    if stop is not None:
        later = [r for r in pairs if r["t"]>stop]
        back = next((r["t"] for r in later if r["far"]<1),None)
        peak = max((r["gap"] for r in later),default=None)
        if back is not None:
            edge = min(r["side4"] for r in rows if first<r["t"]<=back)
            opening = next((r["t"] for r in later if r["t"]>back and r["gap"]>=4),None)
            sustained = int(all(r["state"]=="pair" and r["gap"]>=4 for r in rows if r["t"]>=12))
    early = [r for r in rows if r["t"]<=14]
    smallest = min((r["gap"] for r in early if r["state"]=="pair"),default=None)
    miss = int(all(r["state"]=="pair" and r["gap"]>2 for r in early)
               and smallest<min(early[0]["gap"],early[-1]["gap"]))
    test = int(all(r["state"]=="six" for r in rows if 9<=r["t"]<=9.25))
    a,b = max(stretches(rows,lambda r:r["state"]=="six"),key=lambda x:x[1]-x[0],default=(None,None))
    return (first,empty,stop,back,edge,opening,peak,sustained,smallest,miss,test,a,b,
            sum(r["state"]=="unresolved" for r in rows),rows[-1]["state"])


HEADER = ("case t lower slab n uncertain turn4 jump4 edge4 side4 turn16 jump16 edge16 side16 "
          "positive negative state gap far").split()


def run(lib,g,case,grid,launch,frames,zeros,tests):
    label,h,dt,end,L = grid
    q,left,right,b = launch
    n = 2*round(L/h)+1
    width,steps = round(16/h),round(end/dt)
    assert n//2 > width+steps+3
    assert (math.sqrt(2)*(L+h)+6+b/2)/math.sqrt(1-max(left,right)**2)<(len(g)-4)*DR
    u = np.empty((n,n),complex)
    prev = np.empty_like(u)
    lib.prepare(u.ctypes.data,prev.ctypes.data,n,h,dt,q,left,right,b,g.ctypes.data,DR)
    readings = np.empty(12)
    locations = np.empty((CAP,14))
    rows=[]
    for step in range(steps+1):
        t=step*dt
        lib.measure(u.ctypes.data,prev.ctypes.data,n,h,width,CAP,locations.ctypes.data,readings.ctypes.data)
        count,bad = map(int,readings[2:4])
        if readings[0]<0 or count>CAP or not np.all(np.isfinite(readings)):
            raise ArithmeticError("Detector overflow or nonfinite field")
        roots=locations[:count]
        zeros.writerows((case,t,j,*v) for j,v in enumerate(roots))
        positive = int(np.sum(roots[:,2]>0))
        negative = count-positive
        inner,outer = contour(readings[4:8],step),contour(readings[8:],step)
        gap = far = None
        state = "unresolved"
        if not bad and outer[0]==positive-negative:
            if count==0:
                state="clear" if readings[0]>.03 else "weak"
            elif (positive,negative)==(4,2):
                state="six"
            elif count==2 and positive-negative==1+q:
                state="pair"
                gap=math.hypot(*(roots[1,:2]-roots[0,:2]))
                far=max(math.hypot(x,y) for x,y in roots[:,:2])
            else:
                state="other"
        row=(case,t,readings[0],readings[1] if step else None,count,bad,*inner,*outer,
             positive,negative,state,gap,far)
        rows.append(dict(zip(HEADER,row,strict=True)))
        frames.writerow(row)
        if step<steps:
            lib.propagate(u.ctypes.data,prev.ctypes.data,n,h,dt,width+steps-step-1)
            u,prev=prev,u
    result=verdict(rows,dt)
    tests.writerow((case,*grid,*launch,*result))
    print(case,label,launch,"contact, empty, back",result[:4],"miss, six",result[9:11],flush=True)


def main():
    lib,g=solver(),radial()
    with ExitStack() as stack:
        def table(name,fields):
            f=stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            w=csv.writer(f,lineterminator="\n")
            w.writerow(fields.split())
            return w
        frames=table("frames"," ".join(HEADER))
        zeros=table("zeros","case t index x y sign x0 y0 width ar ai br bi cr ci dr di")
        tests=table("tests","case grid h dt end L second left right b contact empty stop back "
                    "side_min opening peak sustained nearest14 miss six start6 end6 unresolved final")
        for i,grid in enumerate(GRIDS):
            for j,launch in enumerate(LAUNCHES):
                run(lib,g,1+i*len(LAUNCHES)+j,grid,launch,frames,zeros,tests)


if __name__=="__main__":
    main()
