"""Separate receipt, last contact and last sample in a finite chain."""
from itertools import product

from polynomial import UNIT, prepare, encode, conventional
from bounded import edge_kick


def run(a,b,d,capacity):
    j=2*d+1
    dist=2*j+4
    # Each input is present or wholly missing.
    assert all(u is None or (len(u)==d+1 and sum(u)<=capacity) for u in (a,b))
    def label(u):
        return [] if u is None else list(u)+[0]*d+[1]
    aa,bb=map(label,(a,b))
    r=encode(aa,-1,dist)
    l=encode(bb,1,dist)
    if a is not None:
        r.append(-dist-len(r)-2*(j+1))
    latest=dist+2*capacity+3+2*j-1
    w=latest+4*j+9
    p,x=[prepare(w,r,l,t) for t in (-1,0)]
    seen=done=finish=None
    integrals=[0]*(2*j+2)
    contact=[0]*(2*j+1)
    for t in range(latest+2*j+4):
        # Only gap -1 controls the stop. The high marker is logged separately.
        if x[w+2*j+1]-x[w+2*j]>UNIT and seen is None:
            seen=t
        if x[w]-x[w-1]>UNIT and done is None:
            done=t
            finish=done+2*j+3
        for k in range(2*j+2):
            gap=x[w+k+1]-x[w+k]
            integrals[k]+=gap
            if k<=2*j and (done is None or t<=done):
                contact[k]+=max(0,gap-UNIT)
        if t==finish:
            break
        y=[2*u-v for u,v in zip(x,p)]
        for i in range(2*w):
            f=edge_kick(x[i+1]-x[i],24,20)
            y[i]+=f
            y[i+1]-=f
        p,x=x,y
    if a is None or b is None:
        assert done is None and seen is None
        return
    assert done==dist+len(r)+len(l)+2*j-1
    goal=conventional(aa,bb,j)
    assert contact==[2*UNIT*v for v in goal]
    assert integrals[-1]==UNIT*(len(r)+len(l))
    assert [z-integrals[-1] for z in integrals[:-1]]==contact
    return seen,done,finish


def main():
    words=list(product((0,1),repeat=3))
    rows=[run(a,b,2,3) for a,b in product(words,repeat=2)]
    print("binary jobs",len(rows),"high marker before final contact",sum(u<v for u,v,_ in rows))
    words=list(product(range(3),repeat=2))
    rows=[run(a,b,1,4) for a,b in product(words,repeat=2)]
    print("redundant jobs",len(rows),"last contact range",min(v for u,v,w in rows),max(v for u,v,w in rows))
    for a,b in [([0],[0]),([2,1],[1,2]),([1,1,1],[1,1,1])]:
        print(a,b,"first receipt, terminal contact, last required sample",run(a,b,len(a)-1,4))
    for p,q in ((None,None),(None,[0]),([0],None)):
        assert run(p,q,0,1) is None
    print("three whole omissions timed out")


if __name__=="__main__":
    main()
