"""Copy four moments in sequence using linear and quadratic contact Hamiltonians."""
from fractions import Fraction as Q
from itertools import product
from driver_recoil import interact
from packet_shear import express, blank, first


def probe(driver,target,a,b,power):
    d,r=list(driver),list(target)
    for i,j in product(range(len(d)),range(len(r))):
        m,u,v=d[i]
        n,x,y=r[j]
        z=a*u+b*v
        scale=n*x*power*z**(power-1)
        d[i]=m,u-b*scale,v+a*scale
        r[j]=n,x,y+m*z**power
    return d,r


def export(driver):
    kept=[]
    for a,b,power in [(0,1,1),(1,0,1),(1,1,2),(1,-1,2)]:
        d,r=probe(driver,blank(),a,b,power)
        assert d==driver
        kept.append(r)
    p,x,plus,minus=map(first,kept)
    return x,64*((plus-minus)/4-x*p),p


if __name__=="__main__":
    count=0
    for a,b in product(range(-7,8),repeat=2):
        left,right,target=express(a,1),express(b,-1),blank()
        initial=(left,right,target)
        left,target=interact(left,target,"horizontal",1)
        right,target=interact(right,target,"shear",1)
        assert export(target)==(a,b,a*b)
        right,target=interact(right,target,"shear",-1)
        left,target=interact(left,target,"horizontal",-1)
        assert (left,right,target)==initial
        count+=1
    print("pairs restored, product and both roles retained",count)
    print("zero with seven",export([(m,u,v+7*u) for m,u,v in blank()]))
