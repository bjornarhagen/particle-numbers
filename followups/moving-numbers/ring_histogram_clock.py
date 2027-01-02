"""Break timing ambiguity with a weight threshold and a label-blind control."""
from fractions import Fraction as F
from math import ceil
from ring_clock_laws import starts,SCALE,steps


def weights(mean,scale):
    from math import isqrt
    m=int(mean)
    end=m+10*isqrt(m)+50
    x,y=mean.numerator,mean.denominator
    w=[0]*(end+1)
    w[m]=scale
    for i in range(m,0,-1): w[i-1]=w[i]*i*y//x
    for i in range(m,end): w[i+1]=w[i]*x//((i+1)*y)
    den=sum(z+abs(j-m) for j,z in enumerate(w))
    return w,den+F((w[-1]+end-m)*x,(end+1)*y-x)



def untouched(n,depth):
    X={z:[[SCALE]*n for i in range(n)] for z in (-1,1)}
    for _ in range(depth):
        yield X
        Y={}
        for z,M in X.items():
            A=[]
            for i,row in enumerate(M):
                a,b=M[i-1],M[(i+1)%n]
                u=a[-1:]+a[:-1]
                v=row[1:]+row[:-1] if z==1 else row[-1:]+row[:-1]
                A.append([l+r+h+3*c for l,r,h,c in zip(u,b,v,row)])
            for j in range(n):
                A[0][j]-=M[0][j]
                A[j][0]-=M[j][0]
                A[j][j]-=M[j][j]
            Y[z]=[[v//6 for v in row] for row in A]
        X=Y


def histogram(n,d,e,means):
    params=[weights(m,10**22) for m in means]
    depth=max(len(w) for w,v in params)
    site=list(starts(n,d,e))
    columns=[]
    for gen in (untouched(n,depth),steps(n,0,depth),steps(n,1,depth)):
        series=[sum(X[z][i][j] for z,i,j in site) for X in gen]
        obs=[]
        for w,v in params:
            lo=F(sum(u*r for u,r in zip(w,series)),8*SCALE)/v
            hi=lo+1-sum(w)/v+F(2*len(w),SCALE)
            obs.append((lo,hi))
        columns.append(obs)
    return list(zip(*columns))


def score(rows,c):
    assert c>0
    def bounds(k):
        # Over each small interval, use the more adverse endpoint for each term.
        low=min(a[k][0]+c*b[0][0] for a,b in zip(rows,rows[1:]))
        high=max(b[k][1]+c*a[0][1] for a,b in zip(rows,rows[1:]))
        return low,high
    return bounds(1),bounds(2)


def certify(t,c,fine=60):
    rows=histogram(32,4,16,[F(6*j,fine) for j in range((t-1)*fine,(t+1)*fine+1)])
    (x,y),(s,w)=score(rows,c)
    if t==8:
        high,low=w,x
    else:
        high,low=y,s
    assert high<low
    return high,low


if __name__=="__main__":
    for t,c in ((8,F(".13")),(16,F(".25")),(32,F(".73"))):
        high,low=certify(t,c)
        print(t,c,float(high),float(low),float((high+low)/2),ceil(F(9212,1000)/(low-high)**2))
