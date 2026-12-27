"""Pulse echoes on periodic stripes. Use python run.py 94."""
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import lru_cache
from itertools import product
from math import ceil, isqrt, pi, sqrt
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PRIMES = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,
          73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157}
TWINS = [25,65,85,125,145]
SWAPS = [5,13,45,137]
GRIDS = {"main":(8,1/16),"fine":(10,1/32),"time":(8,1/32)}
SHAPES = {"square":(1,1),"rectangle":(2,1),"repeat":(2,2)}
TIMESTEP = .25
RADIUS = 5
DEGREE = 14


def orbits(n):
    return sorted([(a,b) for a in range(isqrt(n)+1) for b in range(a+1)
                   if a*a+b*b==n],reverse=True)


def orientations(n):
    classes = orbits(n)
    if n in TWINS:
        assert len(classes)==2
        return classes
    assert n in SWAPS and len(classes)==1
    return [classes[0],classes[0][::-1]]


def cases():
    for n in TWINS+SWAPS:
        for shape in (["square"] if n in TWINS else SHAPES):
            extra = (n==65 or (n==137 and shape!="square"))
            for grid in (GRIDS if extra else ["main","fine"]):
                for A in (.001,.20):
                    yield n,shape,grid,A


def times(n):
    return np.arange(ceil(1.5*2*pi*sqrt(n)/TIMESTEP)+1)*TIMESTEP


def pulse_integral(radii):
    # Rotate one Fourier vector onto the horizontal axis of the disk.
    # Integrate in y analytically. The chord integral has exponent p+1/2.
    mass = 2.
    for k in range(1,DEGREE+1):
        mass *= k/(k+.5)
    x,w = np.polynomial.legendre.leggauss(96)
    profile = w*(1-x*x)**(DEGREE+.5)*mass*RADIUS**2
    return np.cos(np.outer(radii*RADIUS,x))@profile


def time_sum(t,frequencies,amplitudes):
    result = np.zeros_like(t)
    for j in range(0,len(amplitudes),1024):
        sl = slice(j,j+1024)
        result += np.cos(np.outer(t,frequencies[sl]))@amplitudes[sl]
    return result


def templates(n,shape):
    C,copies = SHAPES[shape]
    D = C*C*n
    # A template sums the physical pulse wavevectors through |q|=16,
    # without using the cutoffs, products or time integrator of the simulation.
    limit = isqrt(256*D)
    i,j = np.mgrid[-limit:limit+1,-limit:limit+1]
    k2 = i*i+C*C*j*j
    mask = (k2<=256*D)&(i%copies==0)
    i,j,k2 = i[mask],j[mask],k2[mask]
    bins,inverse = np.unique(k2,return_inverse=True)
    radial = pulse_integral(np.sqrt(bins/D))
    assert abs(radial[0]-pi*RADIUS**2/(DEGREE+1))<1e-12
    G = copies*radial[inverse]/(4*pi*pi*C*n)
    omega = sqrt(3)
    nu = np.sqrt(2+k2/D)
    weight = -3*sqrt(2)*G/(omega*nu)
    t = times(n)
    rows = []
    for a,b in orientations(n):
        out = (i+C*a)**2+C*C*(j+b)**2
        mu2 = 2+out/D
        low = weight/(mu2-(omega-nu)**2)
        high = weight/(mu2-(omega+nu)**2)
        # Modes sharing the same frequency can be summed before evaluating cosines.
        v = np.sqrt(2+bins/D)
        val = time_sum(t,omega-v,np.bincount(inverse,low))
        val -= time_sum(t,omega+v,np.bincount(inverse,high))
        free = np.bincount(out,high-low)
        nonzero = np.flatnonzero(free)
        val += time_sum(t,np.sqrt(2+nonzero/D),free[nonzero])
        rows.append(val)
    return rows


def stages(w2,dt):
    a = dt/(2-2**(1/3))
    sequence = [a,dt-2*a,a]*round(TIMESTEP/dt)
    w = np.sqrt(w2)
    previous = 0.
    cache,flow = {},[]
    for kick in sequence:
        duration = .5*(previous+kick)
        if duration not in cache:
            s = np.sin(w*duration)
            cache[duration] = np.cos(w*duration),s/w,-w*s
        flow.append((*cache[duration],kick))
        previous = kick
    return flow,cache[a/2]


@lru_cache(None)
def stripe(A,grid):
    # With no localized pulse the entire system is one-dimensional.
    cut,dt = GRIDS[grid]
    k = np.arange(-cut,cut+1)
    flow,edge = stages(2+k*k,dt)
    h = np.zeros(len(k))
    p = np.where(abs(k)==1,A/sqrt(2),0.)
    result = np.zeros(len(times(max(TWINS+SWAPS))))
    for j in range(1,len(result)):
        for c,s,d,interval in flow:
            h,p = c*h+s*p,c*p+d*h
            sq = np.convolve(h,h)
            p -= interval*(3*sq[cut:-cut]+np.convolve(sq,h)[2*cut:-2*cut])
        c,s,d = edge
        h,p = c*h+s*p,c*p+d*h
        result[j] = np.sum(h)
    return result


def side(n,cut):
    return min(2**a*3**b*5**d for a in range(1,11) for b in range(7) for d in range(5)
               if 2**a*3**b*5**d>4*cut*sqrt(n))


def simulate(job):
    (n,shape,grid,A),direction = job
    C,copies = SHAPES[shape]
    cut,dt = GRIDS[grid]
    L = 2*pi*sqrt(n)
    ny = side(n,cut)
    nx = C*ny
    xx = np.arange(nx)%(nx//copies)
    yy = np.arange(ny)
    r2 = (L/ny)**2*(np.minimum(xx,nx//copies-xx)[:,None]**2+
                     np.minimum(yy,ny-yy)**2)
    pulse = np.maximum(0.,1-r2/RADIUS**2)**DEGREE
    u = np.arange(nx)
    u = np.where(u*2>nx,u-nx,u)
    v = np.arange(ny//2+1)
    sq = u[:,None]**2+(C*v)**2
    ii,jj = np.nonzero(sq<=cut**2*C**2*n)
    i,j = u[ii],v[jj]
    w2 = 2+sq[ii,jj]/(C*C*n)
    weights = np.where(j>0,2.,1.)
    detector = weights*np.exp(1j*i/(C*sqrt(n)))
    flow,edge = stages(w2,dt)
    field = np.zeros((nx,ny//2+1),complex)
    p = A*np.fft.rfft2(pulse,norm="forward")[ii,jj]
    if direction is not None:
        a,b = direction
        for sign in (1,-1):
            p[(i==sign*C*a)&(j==sign*b)] += A/sqrt(2)
    h = np.zeros_like(p)

    def inverse():
        field[ii,jj] = h
        return np.fft.irfft2(field,norm="forward")

    values = np.zeros((len(times(n)),3))
    for tick in range(len(values)):
        if tick:
            for c,s,d,interval in flow:
                h,p = c*h+s*p,c*p+d*h
                z = inverse()
                force = np.fft.rfft2(z*z*(3+z),norm="forward")
                p -= interval*force[ii,jj]
            c,s,d = edge
            h,p = c*h+s*p,c*p+d*h
        z = inverse()
        energy = .5*np.sum(weights*(abs(p)**2+w2*abs(h)**2))+np.mean(z*z*z*(1+z/4))
        values[tick] = z[0,0],np.sum(detector*h).real,energy
    assert np.isfinite(values).all()
    return values


def rms(x):
    return sqrt(np.mean(x*x))


def decode(X,S1,S2,A):
    contrast = S1-S2
    scale = rms(contrast)
    if scale<1e-5:
        return None,None
    score = np.mean((2*X-S1-S2)*contrast)/scale**2
    margin = .5*abs(abs(score)-.5)*scale*A*A
    return score,margin


def report(job_id,case,model,pulse,one,two):
    n,shape,grid,A = case
    C,copies = SHAPES[shape]
    cut,dt = GRIDS[grid]
    ny = side(n,cut)
    t = times(n)
    L = 2*pi*sqrt(n)
    early,late = t<L-RADIUS,(t>=L)&(t<=1.5*L)
    baseline = stripe(A,grid)[:len(t)]
    X = (one[:,0]-pulse[:,0]-baseline)/A**2
    Y = (two[:,0]-pulse[:,0]-baseline)/A**2
    observed = X-Y
    s1,s2 = model
    contrast = s1-s2
    before = [decode(q[early],s1[early],s2[early],A)[0] for q in (X,Y)]
    after = [decode(q[late],s1[late],s2[late],A) for q in (X,Y)]
    norm = rms(contrast[late])
    error = rms((observed-contrast)[late])/norm if norm>=1e-5 else None
    drift = [np.max(abs(q[:,2]/q[0,2]-1)) for q in (pulse,one,two)]
    a,b = orientations(n)
    trial = (job_id,n,shape,C,copies,*a,*b,A,grid,cut,dt,C*ny,ny,L,*drift,
             rms(contrast[early]),rms(observed[early]),max(abs(observed[early])),
             norm,rms(observed[late]),error,*before,*after[0],*after[1])
    data = np.column_stack((t,one[:,0],two[:,0],pulse[:,0],baseline,
                            one[:,1],two[:,1],pulse[:,2],one[:,2],two[:,2],s1,s2))
    return trial,data


def writer(file,fields):
    out = csv.writer(file,lineterminator="\n")
    out.writerow(fields.split())
    return out


def main():
    with (HERE/"orbits.csv").open("w",newline="") as f:
        table = writer(f,"N prime directions groups a1 b1 a2 b2")
        for n in range(1,161):
            groups = orbits(n)
            count = sum(4 if b==0 or a==b else 8 for a,b in groups)
            assert len(groups)<=2
            pairs = groups+[(None,None)]*(2-len(groups))
            table.writerow((n,int(n in PRIMES),count,len(groups),*pairs[0],*pairs[1]))
    all_cases = list(cases())
    model = {key:templates(*key) for key in dict.fromkeys(c[:2] for c in all_cases)}
    jobs = [(c,q) for c in all_cases for q in (None,*orientations(c[0]))]
    with (HERE/"trials.csv").open("w",newline="") as f, \
         (HERE/"traces.csv").open("w",newline="") as g, \
         ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS","2"))) as pool:
        runs = writer(f,"id N shape width copies a1 b1 a2 b2 A grid cut dt nx ny L "
                      "drift0 drift1 drift2 model_early early max_early model_late late "
                      "error before1 before2 score1 margin1 score2 margin2")
        series = writer(g,"id t first second pulse stripe off1 off2 energy0 energy1 energy2 template1 template2")
        results = pool.map(simulate,jobs)
        for i,c in enumerate(all_cases):
            trial,data = report(i,c,model[c[:2]],next(results),next(results),next(results))
            runs.writerow(trial)
            series.writerows((i,*r) for r in data)
            print(f"94  {i+1}/{len(all_cases)}",*c,flush=True)


if __name__=="__main__":
    main()
