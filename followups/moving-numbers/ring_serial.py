"""A one-sided integer computation of four auxiliary cumulative probabilities."""
from math import isqrt
from fractions import Fraction as F
from ring_affinity import trial_bound,multiplier,dot

S=10**14
TIMES=(1,2,3,4,6)


def poisson(mu,scale=S):
    # Ratios to the mass at the integer mean. Floor all ratios.
    end=mu+10*isqrt(mu)+50
    w=[0]*(end+1)
    w[mu]=scale
    for i in range(mu,0,-1):
        w[i-1]=w[i]*i//mu
    for i in range(mu,end):
        w[i+1]=w[i]*mu//(i+1)
    # Each update multiplies by at most one before flooring.
    den=sum(x+abs(j-mu) for j,x in enumerate(w))
    tail=F((w[-1]+end-mu)*mu,end+1-mu)
    return w,den+tail


def recurrence(n,k,steps,scale=S):
    # Like pair survival, newborn LL reaction, directed HH then LL,
    # and finally LH then directed HH then LL. Distances decrease toward zero.
    D=k+2
    a=[scale]*n
    b=[0]*n
    c=[0]*n
    d=[0]*n
    for _ in range(steps):
        yield a[n//2],d[n//4],d[0]
        g=b[0]
        h=c[-1]
        a,b,c,d=(
            [(a[-1]+a[1])//D]+[(a[j-1]+a[(j+1)%n]+k*a[j])//D for j in range(1,n)],
            [(b[-1]+b[1]+k*scale)//D]+[(b[j-1]+b[(j+1)%n]+k*b[j])//D for j in range(1,n)],
            [(2*c[-1]+k*g)//D]+[(2*c[j-1]+k*c[j])//D for j in range(1,n)],
            [(3*d[-1]+d[1]+2*k*h)//(2*D)]+[(3*d[j-1]+d[(j+1)%n]+2*k*d[j])//(2*D)
                                              for j in range(1,n)])


def estimates(n,k,times=TIMES,scale=S):
    factors=[poisson(t*n*(k+2),scale) for t in times]
    values=list(recurrence(n,k,max(len(w) for w,_ in factors),scale))
    for t,(w,den) in zip(times,factors):
        prob=[sum(x*y for x,y in zip(w,v))/(scale*den) for v in zip(*values)]
        upper=1-prob[0]
        for j,site in enumerate((n//4,0)):
            lower=max(F(0),prob[1+j]-upper)/2
            yield t,site,upper,lower


def cost(x,y):
    if y<=x:
        return None
    p,r=(x,1-x),(y,1-y)
    lo,hi=multiplier(p,r)
    return trial_bound(max(dot(p,hi),dot(r,[1/z for z in lo])))


if __name__=="__main__":
    for k in (1,4,16):
        for n in (8,16,32,64,128):
            grid=list(estimates(n,k))
            for site in (n//4,0):
                candidates=[(cost(x,y),t,x,y) for t,j,x,y in grid
                            if site==j and y>x]
                if candidates:
                    num,t,x,y=min(candidates)
                    print("k,n,site,T,even upper,odd lower,sufficient",k,n,site,n*t,
                          round(float(x),7),round(float(y),7),num)
                else:
                    print("no certificate",k,n,site)
