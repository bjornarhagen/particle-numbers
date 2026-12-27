"""Exact responses to single input and output corruptions. Run python run.py 114."""
from collections import Counter
import csv
from fractions import Fraction as F
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent
SIZES = (3,5,7,9,11,13,15,17,31,33,63,65,127,129,137)
CHANNELS = ("p slots marks active before channel f t T rule90 active_or full_or square cube "
            "pred_rule90 pred_active_or pred_full_or pred_square pred_cube")
VARIANCE = "p coupling rotation variance_x4 sufficient_repeats"
LAW = "positive tie negative mean variance frozen_two redrawn_two"
CONTROLS = ("p e optimum peak independent_x4 zero_x4 aligned_x4 min_x4 min_rotation "
            "max_x4 max_rotation restore_repeats " +
            " ".join(prefix+key for prefix in ("independent_","shared_") for key in LAW.split()))


def rotate(x,s,n):
    return ((x<<s)&((1<<n)-1)) | (x>>(n-s))


def masks(p):
    edges = 1 | 1<<(2*p) | 1<<(4*p)
    block = sum(1<<i for i in range(1,p)) + sum(1<<i for i in range(p+1,2*p,2))
    base = block | block<<(3*p) | block<<(6*p)
    return edges|base,edges|(base<<p)


def windows(x,n,width):
    pair = x | x<<n
    mask = (1<<width)-1
    return Counter((pair>>j)&mask for j in range(n))


def measurements(k,s,w,l,f,t):
    # Active count s of k. Whole-window count l of w.
    parity = (1-(1-2*f)**(k-s)*(1-2*t)**s)/2
    active_or = 1-(1-f)**(k-s)*(1-t)**s
    full_or = 1-(1-f)**(w-l)*(1-t)**l
    mean = (w-l)*f+l*t
    variance = (w-l)*f*(1-f)+l*t*(1-t)
    third = (w-l)*f*(1-f)*(1-2*f)+l*t*(1-t)*(1-2*t)
    return parity,active_or,full_or,mean**2+variance,mean**3+3*mean*variance+third


def prediction(p,k,f,t):
    r,e,z = p//2,k-2,t-f
    return (2*z**2*((1-2*f)**e-(1-2*t)**e),z**2*((1-f)**e-(1-t)**e),
            z**2*(1-t)**r*(1-f)**(r+1)*((1-f)**(2*r)-(1-t)**(2*r)),0,12*r*z**3)


def odd(M,T,s):
    # Uniform choice of T of M marks, of which s are active.
    count = sum(comb(s,j)*comb(M-s,T-j) for j in range(1,min(s,T)+1,2))
    return F(count,comb(M,T))


def channels(p,x,y,taps):
    n,M,w,k = 9*p,x.bit_count(),2*p+1,taps.bit_count()
    short = windows(x,n,w-1)
    short.subtract(windows(y,n,w-1))
    before = max(map(abs,short.values()))
    # A tie of these word counts implies a tie at all shorter widths.
    counts = Counter()
    for bits,sign in ((x,1),(y,-1)):
        for word,a in windows(bits,n,w).items():
            counts[(word&taps).bit_count(),word.bit_count()] += sign*a
    obs = [(s,l,a) for (s,l),a in counts.items() if a]
    header = p,n,M,k,before
    cases = [("clean",F(0),F(1)),("flip",F(1,4),F(3,4))]
    cases.extend(("retain",F(0),t) for t in (F(1,4),F(1,2),F(3,4),F(7,8),F(15,16)))
    for label,f,t in cases:
        values = [F(0)]*5
        for s,l,a in obs:
            for j,c in enumerate(measurements(k,s,w,l,f,t)):
                values[j] += a*c
        yield (*header,label,f,t,"",*values,*prediction(p,k,f,t))

    T = M//2
    fixed = sum(a*odd(M,T,s) for s,_,a in obs)
    predicted = 4*F(T*(T-1),M*(M-1))*odd(M-2,T-2,k-2)
    clean = sum(a*(s%2) for s,_,a in obs)
    complement = sum(a*((k-s)%2) for s,_,a in obs)
    display = sum(a*(F(3,4) if s%2 else F(1,4)) for s,_,a in obs)
    for label,T,value,target in (
            ("fixed_count",T,fixed,predicted),
            ("common_flip","",(3*clean+complement)*F(1,4),0),
            ("common_erase","",clean*F(1,2),0),
            ("display_flip","",display,0)):
        empty = ("",)*4
        yield (*header,label,"","",T,value,*empty,target,*empty)


def multiplicities(x,n,taps):
    # Absolute subsets of marked physical sites, independently of the window start.
    counts = Counter(x&rotate(taps,s,n) for s in range(n))
    counts.pop(0,None)
    return counts


def variances(p,x,y,taps):
    n = 9*p
    X,Y = (multiplicities(bits,n,taps) for bits in (x,y))
    independent = sum(a*a for counts in (X,Y) for a in counts.values())
    common = [independent-2*sum(a*X.get(rotate(bits,s,n),0) for bits,a in Y.items())
              for s in range(n)]
    return independent,common


def statistics(hist):
    def moment(k):
        return sum(F(count,total)*gap**k for gap,count in hist.items())
    total = sum(hist.values())
    mean = moment(1)
    variance = moment(2)-mean**2
    signs = [F(sum(a for d,a in hist.items() if (d>0)-(d<0)==s),total) for s in (1,0,-1)]
    # Enumerate pairs of independent trials for the two-reading comparison.
    redrawn = sum(F(a*b,total**2)*(F(d+e,2)-mean)**2
                  for d,a in hist.items() for e,b in hist.items())
    frozen = sum(F(a,total)*(F(d+d,2)-mean)**2 for d,a in hist.items())
    return *signs,mean,variance,frozen,redrawn


def submasks(bits):
    x = bits
    while x:
        yield x
        x = (x-1)&bits
    yield 0


def small_law(x,y,p=3):
    """Update the two periodic rings directly, including correlated draws."""
    n = 9*p

    def population(w):
        for _ in range(p):
            w = rotate(w,1,n)^rotate(w,n-1,n)
        return w.bit_count()

    X,Y = (Counter(map(population,submasks(bits))) for bits in (x,y))
    independent = Counter()
    for u,a in X.items():
        for v,b in Y.items():
            independent[u-v] += a*b
    shared = Counter(population(w&x)-population(w&y) for w in submasks(x|y))
    return *statistics(independent),*statistics(shared)


def optimize(e):
    lo,hi = 0.,1.
    for _ in range(64):
        y = (lo+hi)/2
        if e*y**(e-1)+(e+2)*y**e>2:
            hi = y
        else:
            lo = y
    t = (1+(lo+hi)/2)/2
    return t,2*t*t*(1-(1-2*t)**e)


def controls(p,x,y,k,independent,common):
    N = 1
    sites = 2*x.bit_count()
    while 20*((1<<N)-1)**sites < 19*(1<<(N*sites)):
        N += 1
    low,high = min(common),max(common)
    law = small_law(x,y) if p==3 else ("",)*(2*len(LAW.split()))
    return (p,k-2,*optimize(k-2),independent,common[0],common[-p],low,common.index(low),
            high,common.index(high),N,*law)


def write(name,header,rows):
    with (HERE/name).open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    means,variance,summary = [],[],[]
    for p in SIZES:
        x,y = masks(p)
        taps = sum(1<<(2*i) for i in range(p+1) if (i&p)==i)
        means.extend(channels(p,x,y,taps))
        independent,common = variances(p,x,y,taps)
        variance.append((p,"independent","",independent,19*independent))
        variance.extend((p,"shared",s,v,19*v) for s,v in enumerate(common))
        summary.append(controls(p,x,y,taps.bit_count(),independent,common))
    write("channels.csv",CHANNELS,means)
    write("variance.csv",VARIANCE,variance)
    write("controls.csv",CONTROLS,summary)
    print(f"114  Measured {len(means)} channel tests, {len(variance):,} variances, "
          f"{len(summary)} control rows.")


if __name__=="__main__":
    run()
