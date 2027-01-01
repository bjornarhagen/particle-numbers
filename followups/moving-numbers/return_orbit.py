"""Contacts sorted by position along fixed harmonic tracks, with one outgoing port."""
from math import asin, pi
from itertools import product
from packet_chain import graph
from packet_shear import blank, express, first
from driver_recoil import interact


def layout(gates):
    tau=[4*(i+1) for i in range(len(gates))]
    return tau,tau[-1]+8


def itinerary(gates):
    tau,h=layout(gates)
    jobs=[]
    for i,(sig,edges) in enumerate(gates):
        for j,mode,sign in edges:
            assert i>j and gates[j][0]==-sig
            t=h*asin((tau[i]+tau[j])/(2*h))
            jobs.append((t,i,j,mode,sign))
            jobs.append((pi*h-t,i,j,mode,-sign))
    jobs.append((pi*h/2,len(gates),len(gates)-1,"vertical",1))
    return sorted(jobs)


def cycle(gates,seeds,flip=True):
    work=seeds+[blank() for _ in range(len(gates)-len(seeds))]
    initial=work.copy()
    fields=work+[blank()]
    _,h=layout(gates)
    for t,i,j,mode,sign in itinerary(gates):
        if not flip and t>pi*h/2:
            sign=-sign
        fields[j],fields[i]=interact(fields[j],fields[i],mode,sign)
    return initial,fields[:-1],fields[-1]


if __name__=="__main__":
    count=failed=0
    for a,b,c in product(range(-3,4),repeat=3):
        seeds=[express(a,1),express(b,-2),express(c,3)]
        start,end,answer=cycle(graph,seeds)
        assert start==end and first(answer)==(a+b)*(a-b)+c
        before,wrong,out=cycle(graph,seeds,False)
        assert answer==out
        failed+=before!=wrong
        count+=1
    print("complete cycles",count,"contacts",len(itinerary(graph)))
    print("same-sign return, wrong work states",failed)
    assert failed>0
    for flip in (True,False):
        x,y,z=cycle(graph,[express(w,0) for w in (2,1,4)],flip)
        print("sign reverses",flip,"answer",first(z),"work readings",[str(first(r)) for r in y])
