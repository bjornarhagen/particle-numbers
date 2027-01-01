"""Unit mass is a separate input from mean strength. Each lobe has two pairs."""
from fractions import Fraction as Q
from itertools import product
from packet_shear import blank, first, express


def extra(packet):
    return [(m,u,v,0,0) for m,u,v in packet]


def pass_gate(driver,target,mode,sign=1):
    d,r=list(driver),list(target)
    for i,j in product(range(len(d)),range(len(r))):
        m,x,y,h,k=d[i]
        n,u,v,w,z=r[j]
        if mode=="a":
            x+=sign*n*v
            u+=sign*m*y
            w+=sign*m
        elif mode=="b":
            x-=sign*n*u*u/2
            v+=sign*m*y*u
            z+=sign*m*w
        elif mode=="out":
            x-=sign*n*u
            h-=sign*n*w
            v+=sign*m*y
            z+=sign*m*k
        else:
            raise ValueError(mode)
        d[i]=m,x,y,h,k
        r[j]=n,u,v,w,z
    return d,r


def run(a,b,work,out,copy_at=2):
    packets=[a,b]
    for i in range(5):
        if i==copy_at:
            work,out=pass_gate(work,out,"out")
        if i<4:
            k=(0,1,1,0)[i]
            packets[k],work=pass_gate(packets[k],work,"ab"[k],1 if i<2 else -1)
    return *packets,work,out


if __name__=="__main__":
    state=extra(blank())
    n=zeros=rejected=0
    for a,b in product([None]+list(range(-5,6)),repeat=2):
        x=[] if a is None else extra(express(a,2))
        y=[] if b is None else extra(express(b,-1))
        for t in range(5):
            i,j,k,out=run(x,y,state,extra(blank()),t)
            assert (i,j,k)==(x,y,state)
            state=k
            good=t==2 and x!=[] and y!=[]
            assert first(out,4)==int(good)
            assert first(out)==(a*b if good else 0)
            n+=1
            zeros+=int(good and a*b==0)
            rejected+=int(not good)
    print("slots, valid zero, unmarked",n,zeros,rejected)
