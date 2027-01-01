"""Compare signed packets and rational arithmetic on nested programs."""
from itertools import product
from operator import add, sub, mul, truediv
from subtraction_view import combine, read_pair


if __name__=="__main__":
    units=[(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(-1,0,0,0),(0,0,0,0)]
    pairs=list(product(units,units[:-1]))
    count=0
    for x,y in product(pairs,repeat=2):
        for op,f in zip("+-*/",(add,sub,mul,truediv)):
            a,b=map(read_pair,(x,y))
            if op=="/" and not b:
                continue
            t=combine(x,y,op)
            assert read_pair(t)==f(a,b)
            r=combine(t,x,"-")
            assert read_pair(combine(r,t,"*"))==(f(a,b)-a)*f(a,b)
            count+=1
    print("rational and nested program pairs",count)
