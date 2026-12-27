"""Rotate initial data, evolve on a fixed mesh and withhold one field zero. Run python run.py 78."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
from itertools import combinations, product
from math import atan2, cos, degrees, sin, sqrt
import os
from pathlib import Path

import numpy as np

import recheck


HERE = Path(__file__).resolve().parent
FAMILIES = {
    "centered": (0,.97,.97,7),
    "plus": (.25,.97,.97,8),
    "minus": (-.25,.97,.97,None),
    "uneven": (.25,.972,.968,9),
}
FRAMES = ("case tick time family h angle n uncertain winding jump edge signed resolved "
          "reference_error far0 far1 near0 near1 mid0 mid1 relative shear acute ratio diameter")
ROOTS = "case tick index x y sign x0 y0 width ar ai br bi cr ci dr di"
SHAPES = ("case tick hidden a b p gap resolved area guess_x guess_y error fraction "
          "reflect_error longest_error")


def factor(x, y, speed, profile):
    """Evaluate 59's moving core in launch coordinates."""
    gamma = 1/sqrt(1-speed**2)
    x = x*gamma
    radius = np.hypot(x,y)
    s = radius/recheck.DR-.5
    j = np.floor(s).astype(int)
    t = s-j
    assert j.max()+2<len(profile) and radius.min()>0
    def sample(k):
        return profile[np.maximum(k,-k-1)]
    a,b,c,d = (sample(j+k) for k in (-1,0,1,2))
    cubic = (d-3*c+3*b-a)/6
    quad = (c-2*b+a)/2
    linear = (c-a)/2-cubic
    value = b+t*(linear+t*(quad+t*cubic))
    slope = (linear+t*(2*quad+3*t*cubic))/recheck.DR
    z = x+1j*y
    return value*z, -gamma*speed*(value+z*(slope*x/radius))


def launch(profile, family, h, angle, extent):
    b, left, right, _ = FAMILIES[family]
    dt = h/2
    axis = np.arange(-extent,extent+1)
    u = np.empty((len(axis),len(axis)),complex)
    old = np.empty_like(u)
    for first in range(0,len(axis),64):
        rows = slice(first,first+64)
        X,Y = (axis[None,:]+.31)*h,(axis[rows,None]+.17)*h
        x,y = cos(angle)*X+sin(angle)*Y, cos(angle)*Y-sin(angle)*X
        l, dl = factor(x+6,y-b/2,left,profile)
        r, dr = factor(x-6,y+b/2,-right,profile)
        u[rows] = l*r
        old[rows] = u[rows]-dt*(l*dr+r*dl)
    f = u[1:-1,1:-1]
    axial = u[1:-1,:-2]+u[1:-1,2:]+u[:-2,1:-1]+u[2:,1:-1]
    diagonal = u[:-2,:-2]+u[:-2,2:]+u[2:,:-2]+u[2:,2:]
    accel = (4*axial+diagonal-20*f)/(6*h*h)+(1-abs(f)**2)*f
    old[1:-1,1:-1] += .5*dt**2*accel
    return u, old


def complete(far, visible):
    """Return predictions from five locations. The missing corner and all signs are absent."""
    center = sum(far)/2
    ordered = sorted(visible,key=lambda z:(z.real,z.imag))
    def candidates():
        for a,b in combinations(ordered,2):
            p, = [v for v in ordered if v!=a and v!=b]
            yield abs((a+b)/2-center),a,b,p
    choices = sorted(candidates(),key=lambda y:y[0])
    delta,a,b,p = choices[0]
    gap = choices[1][0]-delta
    _,l,r,s = max(choices,key=lambda y:abs(y[1]-y[2]))
    return (a,b,p),gap,a+b-p,2*center-p,l+r-s


def shapes(key, roots):
    z = [complex(x,y) for x,y in roots[:,:2]]
    assert len(set(z))==6
    far = max(combinations(range(6),2),key=lambda ij:abs(z[ij[1]]-z[ij[0]]))
    anchors = [z[i] for i in far]
    center = sum(anchors)/2
    inner = sorted((i for i in range(6) if i not in far),key=lambda i:abs(z[i]-center))
    near, mid = inner[:2], inner[2:]
    e,v,w = (z[j]-z[i] for i,j in (far,near,mid))
    direction = e/v
    shear = direction.real*direction.imag/abs(direction)**2
    acute = degrees(atan2(abs((w/v).imag),abs((w/v).real)))
    diameter = max(abs(z[j]-z[i]) for i,j in combinations(inner,2))
    signs = roots[:,2]
    relative = all(signs[i]==signs[far[0]]*(1 if i in near or i in far else -1) for i in range(6))
    rows = []
    for hidden in inner:
        visible = [z[i] for i in inner if i!=hidden]
        (a,b,p),gap,guess,reflect,longest = complete(anchors,visible)
        area = ((b-a).conjugate()*(p-a)).imag/2
        error = abs(guess-z[hidden])
        rows.append((*key,hidden,z.index(a),z.index(b),z.index(p),gap,int(gap>1e-10),
                     area,guess.real,guess.imag,error,error/diameter,
                     abs(reflect-z[hidden]),abs(longest-z[hidden])))
    return (*far,*near,*mid,int(relative),shear,acute,abs(v/w),diameter),rows


def simulate(lib, profile, reference, case):
    i,(family,h,angle) = case
    steps,width = round(20/h),round(16/h)
    extent = steps+width+4
    u,old = launch(profile,family,h,angle,extent)
    locations = np.empty((recheck.CAP,14))
    readings = np.empty(12)
    frames,points,predictions = [],[],[]
    for tick in range(steps+1):
        key = i,tick
        time = tick*h/2
        lib.measure(u.ctypes.data,old.ctypes.data,len(u),h,width,recheck.CAP,
                    locations.ctypes.data,readings.ctypes.data)
        n,bad = map(int,readings[2:4])
        assert readings[0]>=0 and 0<=n<=recheck.CAP and np.isfinite(readings).all()
        roots = locations[:n]
        points.extend((*key,j,*root) for j,root in enumerate(roots))
        total = int(roots[:,2].sum())
        winding,jump,edge,_ = recheck.contour(readings[8:],tick)
        ok = total==winding and bad==0
        old_case = FAMILIES[family][-1]
        ref_error = None
        if angle==0 and old_case:
            axis = reference[old_case+(18 if h<.1 else 0),time]
            assert len(axis)==n and np.array_equal(np.array(axis)[:,2],roots[:,2])
            ref_error = np.max(np.linalg.norm(np.array(axis)[:,:2]-roots[:,:2],axis=1))
        measures = (None,)*11
        if ok and n==6:
            measures,patches = shapes(key,roots)
            predictions.extend(patches)
        frames.append((*key,time,family,h,angle,n,bad,winding,jump,edge,total,int(ok),
                       ref_error,*measures))
        if tick<steps:
            lib.propagate(u.ctypes.data,old.ctypes.data,len(u),h,h/2,width+steps-tick-1)
            u,old = old,u
    print(i,family,h,angle,"six-point frames",len(predictions)//4,flush=True)
    return frames,points,predictions


def main():
    reference = defaultdict(list)
    with (HERE/"zeros.csv").open() as f:
        for row in csv.DictReader(f):
            k = int(row["case"]),float(row["t"])
            reference[k].append(tuple(float(row[c]) for c in ("x","y","sign")))
    lib,profile = recheck.solver(),recheck.radial()
    with ExitStack() as stack:
        def writer(name,header):
            f = stack.enter_context((HERE/name).open("w",newline=""))
            w = csv.writer(f,lineterminator="\n")
            w.writerow(header.split())
            return w
        tables = writer("frames.csv",FRAMES),writer("roots.csv",ROOTS),writer("shapes.csv",SHAPES)
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS","2"))))
        cases = enumerate(product(FAMILIES,(.125,.0625),(0,.37,1.10)))
        for result in pool.map(lambda case:simulate(lib,profile,reference,case),cases):
            for w,rows in zip(tables,result,strict=True):
                w.writerows(rows)


if __name__=="__main__":
    main()
