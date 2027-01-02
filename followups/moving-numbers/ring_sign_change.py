"""Exact signs of the terminal weight gap on small rings with immediate contacts."""
from fractions import Fraction as F
from ring_serial import poisson


def starts(n,d):
    # Reflect the sites too when changing a majority of negatives to positives.
    sites=(0,d,n//2)
    yield 1,d,n//2
    yield 1,-d%n,n//2
    for j in range(3):
        a,b,c=sites[j-2],sites[j-1],sites[j]
        yield -1,(b-a)%n,(c-a)%n
        yield -1,(a-b)%n,(a-c)%n


def paths(n,depth):
    # S and P are scaled chances of meeting from a parallel or opposing pair.
    S=P=[1]+[0]*(n-1)
    a=list(range(n))
    ix=[(j-1)%n for j in a]
    iy=[(j+1)%n for j in a]
    scale=1
    X={z:[[0]*n for j in a] for z in (-1,1)}
    for k in range(depth):
        for z in (-1,1):
            M=X[z]
            for j in a:
                M[0][j]=S[j]-P[-j] if z==1 else P[j]-S[j]
                M[j][0]=M[j][j]=0 if z==-1 else M[0][j]
                if z==1:
                    M[j][j]=S[-j]-P[j]
        yield X,scale
        X={z:[[M[ix[i]][ix[j]]+M[iy[i]][j]+M[i][(j+z)%n] for j in a]
              for i in a] for z,M in X.items()}
        scale*=3
        S=[scale]+[S[j]+S[j-1]+S[iy[j]] for j in a[1:]]
        P=[scale]+[P[j]+2*P[j-1] for j in a[1:]]


def intervals(n,ds,times):
    # E lower weights times exact signed gap. Missing mass costs at most itself.
    factors=[poisson(3*t,10**22) for t in times]
    keys=[(d,t) for d in ds for t in times]
    hints={d:list(starts(n,d)) for d in ds}
    tot={k:0 for k in keys}
    depth=max(len(w) for w,v in factors)
    for k,(X,m) in enumerate(paths(n,depth)):
        for d in ds:
            delta=sum(X[z][x][y] for z,x,y in hints[d])
            for t,(w,den) in zip(times,factors):
                if k<len(w):
                    tot[d,t]+=delta*w[k]*3**(depth-1-k)
    out={}
    for t,(w,den) in zip(times,factors):
        rem=1-sum(w)/den
        for d in ds:
            v=F(tot[d,t],16*3**(depth-1))/den
            out[d,t]=(v-rem,v+rem)
    return out


if __name__=="__main__":
    for n in (32,64):
        for (d,t),(lo,hi) in intervals(n,(0,1,4,8),(n//4,n//4+4,n//2,n)).items():
            assert hi-lo<F(1,10**14)
            print(n,d,t,round(float(lo),9))
