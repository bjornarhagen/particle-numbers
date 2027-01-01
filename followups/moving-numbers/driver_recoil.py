"""Reciprocal contact maps acting on every individual lobe of two packets."""
from fractions import Fraction as Q
from itertools import product
from packet_shear import blank, express, first
from packet_chain import events, graph


def interact(driver,target,mode,sign):
    left=list(driver)
    right=list(target)
    for i,j in product(range(len(left)),range(len(right))):
        m,x,y=left[i]
        n,u,v=right[j]
        if mode=="horizontal":
            left[i]=m,x+sign*n*v,y
            right[j]=n,u+sign*m*y,v
        elif mode=="vertical":
            left[i]=m,x-sign*n*u,y
            right[j]=n,u,v+sign*m*y
        elif mode=="shear":
            left[i]=m,x-sign*n*u*u*Q(1,2),y
            right[j]=n,u,v+sign*m*y*u
        else:
            raise ValueError(mode)
    return left,right


if __name__=="__main__":
    count=0
    for a,b,c in product(range(-3,4),repeat=3):
        fields=[express(a,-2),express(b,1),express(c,-1)]+[blank() for _ in range(5)]
        for t,i,j,mode,s in events(graph):
            old=first(fields[j])
            fields[j],fields[i]=interact(fields[j],fields[i],mode,s)
            assert first(fields[j])==old
        assert first(fields[-1])==(a+b)*(a-b)+c
        count+=1
    print("programs with recoil",count)
    left,right=express(0,1),blank()
    a,b=interact(left,right,"shear",1)
    assert first(a)==first(b)==0 and first(a,1)-first(left,1)==-Q(1,128)
    print("hidden recoil",first(a,1)-first(left,1))
