"""Finite point masses: exact readings at a real exponential base."""
from fractions import Fraction as Q
from itertools import product


def convolve(a,b):
    c={}
    for x,u in a.items():
        for y,v in b.items():
            c[x+y]=c.get(x+y,0)+u*v
    return {x:v for x,v in c.items() if v}


def read(a,base):
    return sum(v*Q(base)**x for x,v in a.items())


def reflect(a):
    return {-x:v for x,v in a.items()}


if __name__=="__main__":
    words=[dict(zip((-1,0,1),w)) for w in product((-1,0,1),repeat=3)]
    for a,b in product(words,repeat=2):
        for t in (Q(1,2),1,2):
            assert read(convolve(a,b),t)==read(a,t)*read(b,t)
            assert read(reflect(a),t)==read(a,1/Q(t))
    print("pairs checked at three real exponential bases",len(words)**2)
    a={1:1,0:-1}
    for t in (Q(1,2),1,2):
        print("base, original, reflected, squared",t,read(a,t),read(reflect(a),t),read(convolve(a,a),t))
