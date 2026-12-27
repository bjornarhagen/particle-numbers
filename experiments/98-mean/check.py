"""Verify cubic coupling, the ideal labels, controls and detector budgets."""
from collections import defaultdict
import csv
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import gcd, isclose, pi, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
SIZES = range(7,18)
PRIMES = (7,11,13,17)
TIMES = (.25,1.,2.)
GRIDS = (16,32)
EPS = np.array([.5,.25,.125,.0625])
TESTS = ("reverse","even","raw","linear","leak")
MODELS = ("e500","e250","e125","e0625","R2","R3","R4")
EXTRA = ("direct","leading","plain","continuous")
PI = "3.141592653589793238462643383279502884197169399375105820974944592307816406"


def rows(name):
    with (HERE/(name+".csv")).open() as stream:
        yield from csv.DictReader(stream)


def same(x,y,atol=1e-12):
    assert isclose(x,y,abs_tol=atol,rel_tol=1e-10),(x,y)


def continuum():
    """Integrate in first-order form, independently of the power series."""
    h = 1/2048
    def rhs(z):
        x,y,a,b,full,direct = z[:6]
        cubic = -6*x*x*y
        push = [-x,-4*y,x*x-6*a,x*y-3*b,4*a*y+8*b*x+cubic,cubic]
        return np.concatenate((z[6:],push-.08*z[6:]))
    z = np.zeros(12)
    z[6:8] = 1
    out = {}
    for i in range(1,4097):
        a = rhs(z)
        b = rhs(z+h*a/2)
        c = rhs(z+h*b/2)
        d = rhs(z+h*c)
        z += h*(a+2*b+2*c+d)/6
        if i*h in TIMES:
            out[i*h] = z[4:6].copy()
    return out


def convolution(n,q):
    """Unit amplitudes at ±1,±2. Use explicit mode convolution for the mean."""
    h,d = 2*pi/(n*q),1/(4*q)
    decay = .04*d
    laplace = lambda k: (np.cos(k*h)-1)*2/h**2
    # y occupies modes -2 through 2, x occupies -4 through 4.
    ly = laplace(np.arange(-2,3))
    lx = laplace(np.arange(-4,5))-2
    y,x,u = np.zeros(5),np.zeros(9),np.zeros(2)
    vy,vx,vu = np.array([1.,1.,0.,1.,1.])*(1+decay),x.copy(),u.copy()
    result = {}
    def update(v,force):
        return ((1-decay)*v+d*force)/(1+decay)
    for j in range(1,8*q+1):
        square = np.convolve(y,y)
        cubic = -np.convolve(square,y)[6]
        mixed = -2*np.convolve(x,y)[6]
        vu = update(vu,np.array([cubic+mixed,cubic]))
        vx = update(vx,lx*x-square)
        vy = update(vy,ly*y)
        x += d*vx
        y += d*vy
        u += d*vu
        if j*d in TIMES:
            result[j*d] = u.copy()
    return result


def calibration():
    continuous = continuum()
    gains = {(n,q):convolution(n,q) for n,q in product(SIZES,GRIDS)}
    saved = {}
    for row in rows("gains"):
        n,q,t = int(row["n"]),int(row["q"]),float(row["time"])
        assert (n,q,t) not in saved
        values = {k:float(v) for k,v in row.items()}
        same(values["h"],2*pi/(n*q))
        same(values["d"],1/(4*q))
        for j in range(1,4):
            sample = (np.arange(q)+.5)/q-.5
            same(values[f"p{j}"],np.cos(2*pi*j*sample/n).mean())
        for j,label in enumerate(("gain","direct")):
            same(values[label],gains[n,q][t][j])
        same(values["continuous"],continuous[t][0])
        same(values["direct_continuous"],continuous[t][1])
        same(values["leading"],-.3*t**5)
        saved[n,q,t] = values
    assert set(saved)==set(product(SIZES,GRIDS,TIMES))
    return saved


def canonical(mask,n):
    word = f"{mask:0{n}b}"
    return min(int(word[i:]+word[:i],2) for i in range(n))


def dictionary(n,words):
    """Sum the marked roots with 60-digit decimal arithmetic."""
    with localcontext() as ctx:
        ctx.prec = 60
        z = -2*Decimal(PI)/n
        c,s = Decimal(1),z
        cos_t,sin_t = c,s
        for k in range(2,70,2):
            cos_t = -cos_t*z*z/(k*(k-1))
            sin_t = -sin_t*z*z/(k*(k+1))
            c += cos_t
            s += sin_t
        roots = [(Decimal(1),Decimal(0))]
        for _ in range(n-1):
            x,y = roots[-1]
            roots.append((x*c-y*s,x*s+y*c))
        target = []
        for word in words:
            on = [j for j in range(n) if word&(1<<j)]
            a,b,u,v = [sum(roots[(f*j)%n][k] for j in on) for f in (1,2) for k in (0,1)]
            re = (a*a-b*b)*u+2*a*b*v
            im = 2*a*b*u-(a*a-b*b)*v
            target.append(float((2*re+im)/(10*n**3)))
    return np.array(target)


def parse(text,count):
    a = np.fromstring(text,sep=" ")
    assert len(a)==count and np.isfinite(a).all()
    return a


def fields():
    grouped = defaultdict(list)
    for row in rows("fields"):
        grouped[int(row["n"])].append(row)
    assert set(grouped)==set(SIZES)
    data = {}
    for n,table in grouped.items():
        masks = [int(r["mask"]) for r in table]
        assert len(masks)==sum(2**gcd(n,i) for i in range(n))//n-2
        assert masks==sorted(set(masks))
        assert all(0<w<(1<<n)-1 and w==canonical(w,n) for w in masks)
        index = {m:i for i,m in enumerate(masks)}
        reverse = []
        for mask,row in zip(masks,table,strict=True):
            reflected = sum(1<<(-k%n) for k in range(n) if mask>>k&1)
            mirror = canonical(reflected,n)
            assert int(row["reflected"])==mirror
            reverse.append(index[mirror])
        reverse = np.array(reverse)
        assert np.array_equal(reverse[reverse],np.arange(len(table)))
        target = dictionary(n,masks)
        stored = np.array([float(r["target"]) for r in table])
        assert max(abs(target-stored))<1e-16
        if n in PRIMES:
            assert np.min(np.diff(np.sort(target)))>1e-14
        directional = {}
        for q in GRIDS:
            for t in TIMES:
                name = f"d{q}_{round(100*t):03d}"
                directional[q,t] = np.stack([parse(r[name],4) for r in table])
        plain = {q:np.stack([parse(r[f"plain{q}"],4) for r in table]) for q in GRIDS}
        tests = {name:np.stack([parse(r[name],3) for r in table]) for name in TESTS}
        for column in ("error","charge"):
            assert all(0<=float(r[column])<=1e-8 for r in table)
        data[n] = dict(index=index,target=target,stored=stored,mirror=reverse,
                       measured=directional,plain=plain,tests=tests)
    return data


def composite(n,index):
    if n%2==0:
        m = n//2
        a = (1<<m)-1
        b = (a^2)|(2<<m)
    else:
        factor = next(k for k in range(3,n) if n%k==0)
        a,b = (1+sum(1<<i for i in range(j,n,factor)) for j in (1,2))
    left,right = (index[canonical(x,n)] for x in (a,b))
    assert left!=right
    return left,right


def mechanism(gains,data,details):
    outcomes = {}
    for n,case in data.items():
        signals = case["measured"]
        tests = case["tests"]
        rev = case["mirror"]
        output = np.column_stack([signals[16,t][:,1] for t in TIMES])
        unique = rev>np.arange(len(rev))
        compare = {
            "even":np.max(abs(tests["even"]-tests["even"][rev])),
            "reverse":np.max(abs(tests["reverse"]-output[rev])),
            "raw":np.max(abs(tests["raw"]-tests["raw"][rev])),
            "linear":np.max(abs(tests["linear"])),
        }
        if n not in PRIMES:
            i,j = composite(n,case["index"])
            compare["composite"] = max(max(abs(z[i]-z[j])) for z in signals.values())
            if n%2==0:
                compare["opposite"] = max(np.max(abs(z[[i,j]])) for z in signals.values())
        distinct = tuple(np.sum(abs(output[unique,k]-output[rev[unique],k])>1e-12) for k in range(3))
        errors = {}
        passed = []
        for q,t in product(GRIDS,TIMES):
            gain = gains[n,q,t]
            base = signals[q,t]/(gain["p1"]**2*gain["p2"]*EPS**3)
            def worst(name):
                return np.max(abs(base/gain[name]-case["target"][:,None]),axis=0)
            e = worst("gain")
            direct,short = worst("direct")[2],worst("leading")[2]
            errors[q,t] = (e,direct,short)
            if t==2:
                passed.append(e[2]<1e-5 and e[2]<=.35*e[1] and e[1]<=.35*e[0]
                              and 10*e[2]<=min(direct,short))
        outcomes[n] = (compare,distinct,int(unique.sum()),errors,all(passed))
        if details:
            print("Size",n,"controls",compare,"mirror differences",distinct,"of",sum(unique))
            print("   response passed",all(passed),"errors",errors)
    return outcomes


def terms(label):
    if label.startswith("R"):
        count = int(label[-1])
        indices = list(range(4-count,4))
        weights = []
        for j in indices:
            factor = Fraction(1,1)
            for k in indices:
                if j!=k:
                    factor *= Fraction(4**j,4**j-4**k)
            weights.append(float(factor))
        return indices,np.array(weights)
    if label in MODELS[:4]:
        return [MODELS.index(label)],np.ones(1)
    return [1 if label=="leak" else 2],np.ones(1)


def scores(gains,data,details):
    checked = {}
    for row in rows("scores"):
        n,q,label,b = int(row["n"]),int(row["q"]),row["model"],int(row["bits"])
        key = n,q,label,b
        assert n in PRIMES and q in GRIDS and key not in checked
        case = data[n]
        gain = gains[n,q,2.]
        target = case["target"]
        order = np.argsort(target)
        gap = np.min(np.diff(target[order]))
        same(float(row["gap"]),gap,2e-17)
        indices,weights = terms(label)
        assert len(indices)==int(row["launches"]) and len(indices)*b==int(row["total_bits"])
        x = case["measured"][q,2.][:,indices]
        if label=="leak":
            x = case["tests"]["leak"][:,2:3]
        if label=="plain":
            x = case["plain"][q][:,indices]
        response = gain[label if label in ("direct","leading","continuous") else "gain"]
        factors = weights/(response*gain["p1"]**2*gain["p2"]*EPS[indices]**3)
        bias = np.max(abs(x@factors-target))
        clipped = np.zeros(len(x),bool)
        if b:
            clipped = (np.min(x,axis=1)<-2**-10)|(np.max(x,axis=1)>=2**-10)
            x = np.ldexp(np.floor(np.ldexp(x,b+9))+.5,-b-9)
        expected_sample = x@factors
        delta = abs(expected_sample-target)
        assert int(row["count"])==len(target) and int(row["clipped"])==sum(clipped)
        same(float(row["worst"]),max(delta),1e-15)
        same(float(row["rms"]),np.linalg.norm(delta)/sqrt(len(delta)),1e-15)
        # A correct nearest label must be closer than both immediate neighbors.
        left = np.r_[-np.inf,target[order][:-1]]
        right = np.r_[target[order][1:],np.inf]
        rivals = np.minimum(abs(left-expected_sample[order]),abs(right-expected_sample[order]))
        correct = int(np.sum((delta[order]<rivals)&(~clipped[order])))
        assert correct==int(row["correct"]),(key,correct,row["correct"])
        bound = sum(abs(factors))*2**(-10-b) if b else 0.
        same(bound,float(row["rounding_bound"]),1e-17)
        cert = not clipped.any() and bias+bound<gap/2
        assert cert==int(row["certified"])
        if cert:
            assert correct==len(target)
        checked[key] = (gap,max(delta),correct,len(target),bound,int(cert))
    expect = set(product(PRIMES,GRIDS,MODELS,(0,*range(8,53,4))))
    expect.update(product(PRIMES,GRIDS,EXTRA,(0,)))
    expect.update(product(PRIMES,(16,),("leak",),(0,)))
    assert expect==checked.keys()
    if details:
        for n,q in product(PRIMES,GRIDS):
            for model in MODELS+EXTRA+(("leak",) if q==16 else ()):
                values = checked[n,q,model,0]
                bits = [b for b in range(8,53,4) if checked.get((n,q,model,b),(0,))[-1]]
                print("Lookup",n,q,model,"gap/worst/correct/count/bound/certificate",values,
                      "minimum tested certified bits",min(bits,default=None))
    return checked


def review(details=False):
    gains = calibration()
    data = fields()
    outcomes = mechanism(gains,data,details)
    stats = scores(gains,data,details)
    print("98   Verified 16,576 masks, 215,488 field readings and 764 error budgets.",
          sum(outcome[-1] for outcome in outcomes.values()),"of 11 sizes passed the cubic test.")
    return gains,data,outcomes,stats


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    review("--details" in sys.argv)
