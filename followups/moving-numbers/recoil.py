"""Separate physical units and explicit drift/kick reversal at each observer."""
from fractions import Fraction as F
from itertools import product


def quant(x):
    return (-1 if x<0 else 1)*int(abs(x)+F(1,2))


def kick(x):
    a=min(F(480),abs(x))
    return quant(a/6+a**3/13824)*(-1 if x<0 else 1)


def check(a,c):
    U=8080
    D=6
    K=3
    T=23
    B=K*T*(T+1)+1
    sites=list(range(-29,30))
    taps=list(range(-1,4))
    left=[-D-i+2*p for i,p in enumerate(a)]
    right=[D+i+2*q for i,q in enumerate(c)]
    def row(t):
        return {k:U*(sum(j-t<k for j in right)-sum(i+t>=k for i in left))
                for k in sites}
    def step(x,y):
        forces={i:kick(x[i+1]-x[i]) for i in sites[:-1]}
        q={i:F(quant(F(x[i]-y[i],U)),B) for i in taps}
        return {i:forces.get(i,0)-forces.get(i-1,0)-q.get(i,0)
                for i in sites},q
    x=row(0)
    v={i:x[i]-row(-1)[i] for i in sites}
    y=dict.fromkeys(taps,0)
    m=y.copy()
    start=(x,v,y,m)
    for _ in range(T):
        f,q=step(x,y)
        v={i:v[i]+f[i] for i in sites}
        m={i:m[i]+q[i] for i in taps}
        x={i:x[i]+v[i] for i in sites}
        y={i:y[i]+m[i] for i in taps}
        assert all((x[i]+y.get(i,0))%U==0 for i in sites)
    for j in range(3):
        assert B*(m[j+1]-m[j]-m[0]+m[-1])==2*sum(
            p+q==j for p in a for q in c)
    for _ in range(T):
        x={i:x[i]-v[i] for i in sites}
        y={i:y[i]-m[i] for i in taps}
        f,q=step(x,y)
        v={i:v[i]-f[i] for i in sites}
        m={i:m[i]-q[i] for i in taps}
    assert start==(x,v,y,m)


cases=[(),(0,),(1,),(1,0),(0,0),(1,0,0)]
for a,b in product(cases,repeat=2):
    check(a,tuple(reversed(b)))
print("independent rational units and exact reversal",len(cases)**2)
