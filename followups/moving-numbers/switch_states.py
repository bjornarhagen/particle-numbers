"""Enumerate both orientations, intended settings, flip errors and separate outcomes."""
from itertools import product
from fractions import Fraction as F
from reference_switch import drop


def brute(x,y,q,u,err):
    total=0
    for p,s,e,i,j in product((-1,1),repeat=5):
        a=drop(2 if x==p else 1,q)
        b=drop(2 if y==p*s*e else 1,u)
        prob=(err if e<0 else 1-err)*(a if i>0 else 1-a)*(b if j>0 else 1-b)/4
        total+=prob*s*i*j
    return total


if __name__=="__main__":
    n=0
    for x,y,q,u,e in product((-1,1),(-1,1),range(1,7),range(1,7),(F(0),F(1,3),F(1,2),F(2,3))):
        target=x*y*(1-2*e)*(drop(2,q)-drop(1,q))*(drop(2,u)-drop(1,u))
        assert brute(x,y,q,u,e)==target
        n+=1
    print("switch, independent rates and sign errors checked",n)
