"""Flat undirected edge list, initialized once. No arithmetic subroutines at run time."""
from itertools import product


def rounded(u,d):
    n,r=divmod(abs(u),d)
    return (n+int(2*r>=d))*(-1 if u<0 else 1)


def graph(a,b,c):
    # Exponents, degree <= 1, at most three units per input.
    T,B,P=32,12673,409051329
    M=8080
    G=B*P
    signed=lambda h: max(-480*G,min(480*G,h))
    def coarse(h):
        v=signed(h)
        return G*rounded(v**3+2304*G*G*v,13824*G**3)
    def tap(h):
        return P*rounded(h,M*G)
    def nonlinear(h):
        z=max(-97,min(97,rounded(h,P)))
        return z**3+4*z
    def harmonic(h):
        return h
    def chain(n,law):
        start=len(x)
        x.extend([0]*n)
        old.extend([0]*n)
        edges.extend((j,j+1,law) for j in range(start,start+n-1))
        return list(range(start,start+n))
    x,old,edges=[],[],[]
    path=chain(79,coarse)
    for t,field in [(-1,old),(0,x)]:
        locations=[-6-i+2*p+t for i,p in enumerate(sorted(a,reverse=True))]
        locations.extend(6+i+2*p-t for i,p in enumerate(sorted(b)))
        for i in path:
            field[i]=G*M*(sum(q<i-39 for q in locations)-len(a))
    buses=[chain(69,harmonic) for i in range(4)]
    for j,z in enumerate(sorted(c)):
        slot=z*3+sorted(c)[:j].count(z)
        for sign,bus in zip((1,-1),buses):
            x[bus[34+25+slot]]=sign*P
            old[bus[34+26+slot]]=sign*P
    detectors={}
    for i in range(-1,4):
        for r in (0,1):
            line=chain(35,harmonic)
            detectors[i,r]=line
            edges.append((line[0],path[39+i],tap))
            for z in [0,1]:
                edges.append((line[7],buses[2*r+z][34],nonlinear))
    assert len(x)==705
    def advance(now,prev):
        y=[2*z-u for z,u in zip(now,prev)]
        for i,j,law in reversed(edges):
            f=law(now[j]-now[i])
            y[i]+=f
            y[j]-=f
        return y
    initial=old,x
    for _ in range(T):
        old,x=x,advance(x,old)
    def read(i,t):
        a,b=[detectors[i,r] for r in (0,1)]
        j=13-t
        return x[a[j]]-x[b[j]]-x[a[j+2]]+x[b[j+2]]
    for t in range(6):
        for i in range(3):
            signal=read(0,t)-read(-1,t)-read(i+1,t)+read(i,t)
            assert signal==12*sum(p+q==i for p in a for q in b)*(t%3<c.count(t//3))
    for _ in range(T):
        old,x=advance(old,x),old
    assert (old,x)==initial


cases=[(),(0,),(1,),(0,0,1),(0,1,1)]
for a,b,c in product(cases,repeat=3):
    graph(a,b,c)
print("flat graph, every slot before summing, exact time reversal",len(cases)**3)
