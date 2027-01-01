"""Locate each pair of moving lobes on actual harmonic paths, then transport them."""
from math import pi, sin, cos
from random import Random
from fractions import Fraction as Q
from packet_chain import graph
from packet_shear import first, express, blank
from driver_recoil import interact
from return_orbit import layout


def meet(f,a,b):
    if f(a)>0:
        a,b=b,a
    assert f(a)<0<f(b)
    for _ in range(45):
        m=(a+b)/2
        if f(m)<0:
            a=m
        else:
            b=m
    return (a+b)/2


def sweep(gates,data,offsets):
    tau,h=layout(gates)
    n=len(gates)
    T=h*pi/2
    def pos(i,k,t):
        dx,ds=offsets[i][k]
        if i==n:
            return gates[-1][0]*(h-tau[-1]-2*(t-T))+dx+ds*t/h
        return (gates[i][0]*(h*sin(t/h)-tau[i])
                +dx*cos(t/h)+ds*sin(t/h))
    jobs=[]
    for i,(_,wires) in enumerate(gates+[(0,[(n-1,"vertical",1)])]):
        for j,mode,sgn in wires:
            for k in range(len(data[i])):
                for l in range(len(data[j])):
                    def sep(t):
                        return gates[j][0]*(pos(j,l,t)-pos(i,k,t))
                    intervals=[(0,4*T,1)] if i==n else [(0,T,1),(T,2*T,-1)]
                    for lo,hi,s in intervals:
                        a=meet(lambda t:s*sep(t)+.5,lo,hi)
                        b=meet(lambda t:s*sep(t)-.5,lo,hi)
                        jobs.append((a,b,i,j,k,l,mode,s*sgn))
    seq=sorted(jobs)
    for i in range(n+1):
        bands={}
        for a,b,t,d,_,_,_,sgn in seq:
            if i in (t,d):
                key=(t,d,sgn)
                u,v=bands.get(key,(a,b))
                bands[key]=min(a,u),max(b,v)
        ordered=sorted(bands.values())
        assert all(u[1]<v[0] for u,v in zip(ordered,ordered[1:]))
    out=[packet.copy() for packet in data]
    for _,_,i,j,k,l,mode,sgn in seq:
        left,right=interact([out[j][l]],[out[i][k]],mode,sgn)
        out[j][l],out[i][k]=left[0],right[0]
    return out,len(seq)


if __name__=="__main__":
    rng=Random(204)
    total=0
    for _ in range(32):
        a,b,c=[Q(rng.randint(-10,10),5) for _ in range(3)]
        data=[express(a,-1),express(b,2),express(c,3)]+[blank() for _ in range(6)]
        offsets=[[(rng.uniform(-.3,.3),rng.uniform(-.4,.4)) for p in z] for z in data]
        offsets[-1]=[(rng.uniform(-.25,.25),rng.uniform(-.03,.03)) for p in data[-1]]
        out,m=sweep(graph,data,offsets)
        assert out[:-1]==data[:-1] and first(out[-1])==(a+b)*(a-b)+c
        total+=m
    print("32 exact programs with moving lobes, pair encounters",total)
    small=[(1,[]),(1,[]),(-1,[(0,"horizontal",1),(1,"shear",1)])]
    data=[[(Q(1),0,j)] for j in (2,3,0,0)]
    for shift in (0,4):
        out,m=sweep(small,data,[[(z,0)] for z in (-shift,shift,0,0)])
        print("offset",shift,"output",first(out[3]),"working blank",first(out[2]))
        assert (first(out[3]),first(out[2]))==((0,-6) if shift else (6,0))
