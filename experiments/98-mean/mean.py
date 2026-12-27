"""Can the actual nonlinear field produce the cubic reading? Run python run.py 98."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
import ctypes as C
from functools import lru_cache
from math import pi, sin
import os
from pathlib import Path
import subprocess

import numpy as np


HERE = Path(__file__).resolve().parent
GAMMA = .08
SIZES = range(7,18)
PRIMES = (7,11,13,17)
GRIDS = (16,32)
TIMES = (.25,1.,2.)
STRENGTHS = np.array([.5,.25,.125,.0625])
RANGE = 1/1024
GAINS = "n q h d time p1 p2 p3 gain direct continuous direct_continuous leading"
FIELDS = ("n mask reflected target d16_025 d16_100 d16_200 plain16 "
          "d32_025 d32_100 d32_200 plain32 reverse even raw linear leak error charge")
SCORES = ("n q model bits launches total_bits count clipped gap worst rms correct "
          "rounding_bound certified")


def canonical(n,x):
    return min(((x>>j)|(x<<(n-j)))&((1<<n)-1) for j in range(n))


def necklaces(n):
    return np.array([x for x in range(1,(1<<n)-1,2) if x==canonical(n,x)])


def reflection(n,x):
    return canonical(n,int(f"{x:0{n}b}"[::-1],2))


def layout(n,words):
    bits = (words[:,None]>>np.arange(n))&1
    modes = np.fft.rfft(bits,axis=1)[:,1:4]/n
    product = modes[:,0]**2*modes[:,1].conj()
    target = (2*product.real+product.imag)/10
    return bits,modes,target


def slot(n,q):
    return np.array([sin(j*pi/n)/(q*sin(j*pi/(n*q))) for j in (1,2,3)])


def continuum():
    # Polynomial coefficients through degree 79. Products are truncated
    # after multiplication. No simulated reading is used in this response.
    count = 80
    def solve(square,drive=None):
        x = np.zeros(count)
        if drive is None:
            x[1] = 1.
            drive = np.zeros(count)
        for j in range(count-2):
            x[j+2] = (drive[j]-GAMMA*(j+1)*x[j+1]-square*x[j])/((j+1)*(j+2))
        return x
    def mul(x,y):
        return np.convolve(x,y)[:count]
    x,y = solve(1),solve(4)
    a,b = solve(6,mul(x,x)),solve(3,mul(x,y))
    direct = -6*mul(mul(x,x),y)
    full = direct+8*mul(b,x)+4*mul(a,y)
    return np.array([np.polynomial.polynomial.polyval(TIMES,solve(0,r)) for r in (full,direct)]).T


def discrete(n,q):
    d,h = 1/(4*q),2*pi/(q*n)
    half = GAMMA*d/2
    k1,k2 = [(2*sin(j*h/2)/h)**2 for j in (1,2)]
    factors = np.array([k1,k2,k2+2,k1+2,0,0])
    old = -d*(1+half)*np.array([1.,1.,0.,0.,0.,0.])
    current = np.zeros(6)
    records = []
    for step in range(8*q+1):
        if step in (q,4*q,8*q):
            records.append(current[-2:].copy())
        x,y,a,b = current[:4]
        direct = -6*x*x*y
        force = np.array([0.,0.,x*x,x*y,direct+8*x*b+4*y*a,direct])
        nxt = (2*current+d*d*(force-factors*current)-(1-half)*old)/(1+half)
        old,current = current,nxt
    return np.array(records)


def precompute():
    common = continuum()
    gains = {}
    with (HERE/"gains.csv").open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(GAINS.split())
        for n in SIZES:
            for q in GRIDS:
                for t,(gain,direct),pair in zip(TIMES,discrete(n,q),common,strict=True):
                    row = (n,q,2*pi/(n*q),1/(4*q),t,*slot(n,q),gain,direct,*pair,-.3*t**5)
                    gains[n,q,t] = dict(zip(GAINS.split(),row,strict=True))
                    writer.writerow(row)
    return gains


@lru_cache(None)
def basis(n,q):
    theta = ((np.arange(n*q)+.5)/q-.5)*(2*pi/n)
    return np.exp(1j*np.outer([1,2,3],theta))


def inputs(n,q,bits,modes):
    H = 1/(1+1j*np.arange(1,4))
    c = modes*slot(n,q)
    wave = basis(n,q)
    def filtered(response,leak=0.):
        v = c*response
        return 2*(v[:,0,None]*wave[0]+v[:,1,None]*wave[1]+leak*v[:,2,None]*wave[2]).real
    directional = filtered(H)
    signals = [e*directional for e in STRENGTHS]
    if q==16:
        raw = np.repeat(bits-bits.mean(axis=1,keepdims=True),q,axis=1)
        even = filtered(abs(H))
        assert np.max(abs((directional**2-even**2).mean(axis=1)))<1e-13
        signals.extend(.25*v for v in (filtered(H.conj()),even,raw,directional,filtered(H,.001)))
    speeds = np.ascontiguousarray(np.stack(signals,axis=1))
    assert np.max(abs(speeds.mean(axis=-1)))<1e-13
    linear = np.zeros(speeds.shape[:2],dtype=np.int32)
    if q==16:
        linear[:,7] = 1
    return speeds,linear


def compile_kernel():
    path = HERE/"mean.so"
    subprocess.run([os.environ.get("CXX","c++"),"-O3","-std=c++17","-fPIC","-shared",
                    "-ffp-contract=off",str(HERE/"mean.cpp"),"-o",str(path)],check=True)
    f = C.CDLL(str(path)).means
    i,d,p = C.c_int,C.c_double,C.c_void_p
    f.argtypes = [i,i,i,d,d,p,p,p]
    f.restype = i
    return f


def measure(kernel,n,words):
    bits,modes,target = layout(n,words)
    out = {}
    for q in GRIDS:
        speeds,linear = inputs(n,q,bits,modes)
        readings = np.empty((*linear.shape,6))
        arrays = (speeds,linear,readings)
        assert all(a.flags.c_contiguous for a in arrays)
        status = kernel(linear.size,n*q,q,2*pi/(n*q),GAMMA,*(a.ctypes.data for a in arrays))
        if status or not np.isfinite(readings).all():
            raise ArithmeticError(("Invalid run",n,words[0],q,status))
        out[q] = readings
    return out


def pack(z):
    return " ".join(map(str,z))


def fields(n,words,target,results):
    for i,word in enumerate(words):
        row = [n,word,reflection(n,word),target[i]]
        for q in GRIDS:
            row.extend(pack(v) for v in results[q][i,:4,:4].T)
        row.extend(pack(v) for v in results[16][i,4:,:3])
        row.extend(np.maximum(results[16][i,:,4:].max(axis=0),results[32][i,:,4:].max(axis=0)))
        assert len(row)==len(FIELDS.split())
        yield row


def models(readings,gain):
    signal = readings[:,:4,2]
    for j,label in enumerate(("e500","e250","e125","e0625")):
        yield label,signal[:,j:j+1],np.array([1.]),STRENGTHS[j:j+1],gain["gain"]
    for count in (2,3,4):
        strength = STRENGTHS[-count:]
        x = strength**2
        weights = np.array([np.prod(x[x!=u]/(x[x!=u]-u)) for u in x])
        yield f"R{count}",signal[:,-count:],weights,strength,gain["gain"]
    unit = np.ones(1)
    yield "plain",readings[:,2:3,3],unit,STRENGTHS[2:3],gain["gain"]
    for name in ("continuous","direct","leading"):
        yield name,signal[:,2:3],unit,STRENGTHS[2:3],gain[name]
    if gain["q"]==16:
        yield "leak",readings[:,8:9,2],unit,STRENGTHS[1:2],gain["gain"]


def scores(n,q,target,readings,gain):
    # Voronoi cells in the ideal one-dimensional dictionary.
    order = np.argsort(target)
    truth = target[order]
    gap = np.min(np.diff(truth))
    assert gap>0
    middle = (truth[1:]+truth[:-1])/2
    low,high = np.r_[-np.inf,middle],np.r_[middle,np.inf]
    for model,signal,w,eps,response in models(readings,gain):
        coeff = w/(eps**3*response*gain["p1"]**2*gain["p2"])
        s = signal[order]
        budget = [0]
        if model.startswith(("e","R")):
            budget.extend(range(8,53,4))
        for b in budget:
            clipped = np.any((s< -RANGE)|(s>=RANGE),axis=1) if b else np.zeros(len(s),bool)
            if b:
                step = 2*RANGE/2**b
                raw = step*(np.floor(s/step)+.5)
                extra = .5*step*sum(abs(coeff))
            else:
                raw = s
                extra = 0.
            answer = np.sum(raw*coeff,axis=1)
            errors = answer-truth
            correct = np.sum((answer>low)&(answer<high)&(~clipped))
            worst = np.max(abs(errors))
            if b==0:
                bias = worst
            certified = not clipped.any() and bias+extra<gap/2
            yield (n,q,model,b,len(w),b*len(w),len(truth),clipped.sum(),gap,worst,
                   np.sqrt(np.mean(errors**2)),correct,extra,int(certified))


def main():
    gains = precompute()
    kernel = compile_kernel()
    workers = max(1,min(2,int(os.environ.get("WORKERS","2"))))
    with ExitStack() as stack:
        def table(name,header):
            dest = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            writer = csv.writer(dest,lineterminator="\n")
            writer.writerow(header.split())
            return writer
        measured = table("fields",FIELDS)
        summary = table("scores",SCORES)
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))
        total = 0
        for n in SIZES:
            words = necklaces(n)
            _,_,target = layout(n,words)
            batches = [words[i:i+32] for i in range(0,len(words),32)]
            chunks = list(pool.map(lambda w:measure(kernel,n,w),batches))
            results = {q:np.concatenate([d[q] for d in chunks]) for q in GRIDS}
            measured.writerows(fields(n,words,target,results))
            if n in PRIMES:
                for q in GRIDS:
                    summary.writerows(scores(n,q,target,results[q],gains[n,q,2.]))
            total += len(words)
            print("Size",n,len(words),"masks,",total*13,"field launches so far",flush=True)
        assert total==16576


if __name__=="__main__":
    main()
