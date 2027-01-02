"""Absolute one-light probabilities, including all contact waits at unit rates."""
from fractions import Fraction as F
from ring_serial import poisson

SCALE=10**15


def starts(n,d,e):
    # Bring the majority heading to +. Reflect the sites along with the signs.
    for sign in (1,-1):
        sites=0,sign*d%n,sign*e%n
        yield 1,sites[1],sites[2]
        for j in range(3):
            a,b,c=sites[j-2],sites[j-1],sites[j]
            yield -1,(b-a)%n,(c-a)%n


def steps(n,label,depth,scale=SCALE):
    S=P=[0]*n
    X={z:[[0]*n for i in range(n)] for z in (-1,1)}
    for _ in range(depth):
        yield X
        Y={}
        for z,M in X.items():
            A=[]
            for i,row in enumerate(M):
                a,b=M[i-1],M[(i+1)%n]
                u=a[-1:]+a[:-1]
                v=row[1:]+row[:1] if z==1 else row[-1:]+row[:-1]
                A.append([l+r+h+3*c for l,r,h,c in zip(u,b,v,row)])
            for j in range(n):
                R=(S[j]+P[-j])//2
                B=(S[-j]+P[j])//2
                same=z==1
                if label:
                    f=R if same else B
                else:
                    f=S[j] if same else P[j]
                A[0][j]+=f-M[0][j]
                A[j][0]+=(S[j] if same and not label else R)-M[j][0]
                A[j][j]+=(S[-j] if same and not label else B)-M[j][j]
            Y[z]=[[v//6 for v in row] for row in A]
        X=Y
        a=[S[j-1]+S[(j+1)%n]+4*S[j] for j in range(n)]
        b=[2*P[j-1]+4*P[j] for j in range(n)]
        a[0]+=scale-S[0]
        b[0]+=scale-P[0]
        S,P=[v//6 for v in a],[v//6 for v in b]


def observe(n,d,e,times,weights=None):
    """weights counts each of the eight labelled starts, default equiprobable."""
    states=list(starts(n,d,e))
    if weights is None:
        weights=[1]*8
    assert len(weights)==8 and min(weights)>=0 and sum(weights)>0
    params=[(t,*poisson(6*t,10**22)) for t in times]
    depth=max(len(w) for _,w,v in params)
    result={}
    for label in (0,1):
        history=[sum(m*X[z][i][j] for (z,i,j),m in zip(states,weights))
                 for X in steps(n,label,depth)]
        for t,w,v in params:
            lo=F(sum(u*r for u,r in zip(w,history)),sum(weights)*SCALE)/v
            hi=lo+1-sum(w)/v+F(2*len(w),SCALE)
            assert 0<=lo<=hi and hi-lo<F(1,10**9)
            result[t,label]=lo,hi
    return result


if __name__=="__main__":
    times=[t+u for t in (8,16,32) for u in (-1,0,1)]
    data=observe(32,4,16,times)
    for t in times:
        a,b=[data[t,k][0] for k in (0,1)]
        print(t,float(a),float(b),float(a-b))
    for t in (8,16,32):
        assert max(data[t-1,k][1] for k in (0,1))<min(data[t+1,k][0] for k in (0,1))
