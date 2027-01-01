"""Enumerate observer coefficients, then measure future equivalence directly."""
from itertools import product


def mult(x,y):
    a,b,c=x
    d,e,f=y
    return a*d,a*e+b*d,a*f+b*e+c*d


def observe(row,x):
    return sum(i*j for i,j in zip(row,x))


values = list(product((-1,0,1),repeat=3))
pairs = [(x,y,mult(x,y)) for x,y in product(values,repeat=2)]
survivors = [r for r in product(range(-4,5),repeat=3)
             if all(observe(r,z)==observe(r,x)*observe(r,y) for x,y,z in pairs)]
assert survivors == [(0,0,0),(1,0,0)]
print("linear observer survivors",survivors)
for r in [(1,0,0),(1,2,0),(0,1,0),(0,0,1),(2,-1,3)]:
    direct = {tuple(observe(r,mult(x,y)) for y in values) for x in values}
    assert len(direct)==3**(max(i for i,v in enumerate(r) if v)+1)
    print("observer and number of classes",r,len(direct))
