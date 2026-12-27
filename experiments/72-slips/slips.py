"""One uniform field, one angular velocity profile, no further inputs. Run python run.py 72."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
import ctypes as C
import os
from pathlib import Path
import subprocess

import numpy as np


HERE = Path(__file__).resolve().parent
CAP = 20000
TRIAL = ("id h dt gamma strength kind energy0 half0 half work defect error max_charge "
         "late_min late_edge energy turns")
HISTORY = "id tick dip edge turns"
EVENTS = "id tick j abc acd bcd bda ambiguous ar ai br bi cr ci dr di"
FINAL = "id channel values"


def settings():
    for gamma in (.08, .16):
        for a in (.6,1.2,1.8,2.4,3.,3.6,4.2,4.8,5.4,6.,7.2,8.4):
            for h in (.25, .125):
                yield h, .4*h, gamma, a, "main"
            if a in (2.4,4.8,7.2):
                yield .0625, .025, gamma, a, "fine"
                for kind in ("short", "reverse", "mirror", "symmetric"):
                    yield .125, (.025 if kind == "short" else .05), gamma, a, kind


def launch(h, a, kind):
    x = (np.arange(round(256/h))+.375)*h-32

    def smooth(t):
        b = np.clip(t, 0, 1)
        return b**3*(10+b*(-15+6*b))

    def centered(x, symmetric=False):
        g = smooth((x+2)/4)-smooth((x-136)/4 if symmetric else (x-66)/144)
        return g-g.mean()

    g = centered(x)
    if kind == "mirror":
        g = centered((-x+32)%256-32)
    if kind == "reverse":
        g = -g
    if kind == "symmetric":
        other = centered(x, True)
        g = other*(np.linalg.norm(g)/np.linalg.norm(other))
    return a*g


def compile_ring():
    library = HERE/"ring.so"
    subprocess.run([os.environ.get("CXX","c++"), "-O3", "-std=c++17", "-fPIC", "-shared",
                    "-ffp-contract=off", str(HERE/"ring.cpp"), "-o", str(library)],check=True)
    kernel = C.CDLL(str(library)).ring
    i,d,p = C.c_int,C.c_double,C.c_void_p
    kernel.argtypes = [i,d,d,d,i,i,i,i,p,p,p,p,p,p]
    kernel.restype = i
    return kernel


def energy(u, v, h):
    """Integrate the spatial gradient exactly and use Gaussian quadrature for degree four."""
    du, dv = np.roll(u,-1)-u, np.roll(v,-1)-v
    total = .5*np.sum(abs(du)**2)/h
    for point, weight in zip(np.sqrt(.6)*np.array([-1,0,1]), (5/18, 4/9, 5/18)):
        s = .5*(point+1)
        total += h*weight*np.sum(.5*abs(v+s*dv)**2+.25*(1-abs(u+s*du)**2)**2)
    return total


def trial(kernel, key):
    index, h, dt, gamma, a, kind = key
    speed = launch(h, a, kind)
    n = len(speed)
    end, early, stride = (round(t/dt) for t in (640,120,4))
    history = np.empty((early+1+(end-early)//stride, 4))
    patches = np.empty((CAP,15))
    metrics = np.empty(8)
    u, v = np.empty(n, complex), np.empty(n, complex)
    arrays = speed, history, patches, metrics, u, v
    assert all(x.flags.c_contiguous for x in arrays)
    count = kernel(n,h,dt,gamma,end,early,stride,CAP,*(x.ctypes.data for x in arrays))
    if count < 0:
        raise ArithmeticError(("patch overflow or nonfinite field", key, count))
    assert history[-1,0] == end
    summary = (*key, .5*h*np.sum(speed**2), *metrics, energy(u,v,h), int(history[-1,-1]))
    print("Measured", key, "patches", count, "final winding", summary[-1],flush=True)
    return summary, history, patches[:count].copy(), (u.real,u.imag,v.real,v.imag)


def main():
    kernel = compile_ring()
    with ExitStack() as stack:
        def table(name, header):
            dest = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            writer = csv.writer(dest,lineterminator="\n")
            writer.writerow(header.split())
            return writer
        trials = table("trials",TRIAL)
        history = table("history",HISTORY)
        events = table("events",EVENTS)
        final = table("final",FINAL)
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS","2"))))
        keys = [(i,*case) for i,case in enumerate(settings())]
        for summary, samples, patches, channels in pool.map(lambda k: trial(kernel,k), keys):
            i = summary[0]
            trials.writerow(summary)
            history.writerows((i,int(t),f"{dip:.11g}",f"{edge:.11g}",int(n)) for t,dip,edge,n in samples)
            events.writerows((i,*map(int,p[:7]),*p[7:]) for p in patches)
            final.writerows((i,name," ".join(map(str,values)))
                            for name,values in zip(("ur","ui","vr","vi"),channels))


if __name__ == "__main__":
    main()
