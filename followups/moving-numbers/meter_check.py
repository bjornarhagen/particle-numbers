"""Independent normalized position solution on the entire interior."""
from itertools import product


def clip(t,n):
    return max(0,min(t,n))


def position(i,t,a,b):
    if i<=0:
        return clip(t+i-a,b)-clip(t+1-i,a)
    return clip(t+i,b)-clip(t+1-i-b,a)


def sign(v):
    return (v>0)-(v<0)


count=0
for a,b in product(range(13),repeat=2):
    samples=[0,0]
    work=0
    for t in range(-4,a+b+5):
        def x(i):
            return position(i,t,a,b)
        for j in range(-5,7):
            z=2*x(j)-position(j,t-1,a,b)+sign(x(j+1)-x(j))-sign(x(j)-x(j-1))
            assert z==position(j,t+1,a,b)
            count+=1
        h=x(1)-x(0)
        f=sign(h)
        assert f==int(0<=t<a+b)
        work+=f
        samples[t%2]+=h-f
    assert work==a+b and samples==[a*b,a*b]
    assert x(0)==x(1)==b-a
print("interior position identities",count,"both parity sums passed")


# Force impulses in the original grid. An off-by-one step changes the law
# seen by the packet, even though each positive step still saturates.
def force(z):
    n=min(abs(z),480)
    return sign(z)*((n*(2304+n*n)+6912)//13824)


for m in (8079,8080,8081):
    w=32
    p,x=[[m*position(j,t,3,5) for j in range(-w,w+1)] for t in (-6,-5)]
    acc=excess=0
    for t in range(-5,15):
        h=x[w+1]-x[w]
        acc+=force(h)
        excess+=h-force(h)
        y=[2*u-v for u,v in zip(x,p)]
        for i in range(2*w):
            k=force(x[i+1]-x[i])
            y[i]+=k
            y[i+1]-=k
        p,x=x,y
    print("step",m,"raw force and excess",acc,excess)
    assert ((acc,excess)==(8*8080,30*8080))==(m==8080)
