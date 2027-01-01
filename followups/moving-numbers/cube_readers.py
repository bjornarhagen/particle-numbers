"""Exhaust small cubes, including the distinction between admissible and all inputs."""
from fractions import Fraction as Q
from itertools import product
from near_readers import multiply, evaluate, defect


if __name__=="__main__":
    for m in (2,3,4):
        t=Q(1,5)
        states=list(product((-1,0,1),repeat=m))
        errors=[]
        for a,b in product(states,repeat=2):
            p=multiply(a,b)
            value=defect(a,b,t)
            direct=sum(x*y*t**(i+j) for i,x in enumerate(a)
                       for j,y in enumerate(b) if i+j>=m)
            assert direct==value
            if max(map(abs,p))<=1:
                errors.append(abs(value))
        assert t**m<=max(errors)<=m*t**m/(1-t)
        print("order, admitted products, max defect",m,len(errors),max(errors))
    a=(1,-1,0,1)
    b=(0,1,1,-1)
    assert evaluate(tuple(x+y for x,y in zip(a,b)),t)==evaluate(a,t)+evaluate(b,t)
