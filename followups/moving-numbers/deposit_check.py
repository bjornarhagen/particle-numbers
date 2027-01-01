"""A second method splits each transported mass between adjacent grid points."""
from fractions import Fraction as Q
from itertools import product
from math import floor


def deposit(f,axis,amount):
    out={}
    for (u,v),mass in f.items():
        dest=(u+amount,v) if axis==0 else (u,v+amount*u)
        base=floor(dest[axis])
        for j in (base,base+1):
            pos=(j,v) if axis==0 else (u,j)
            piece=mass*(1-abs(dest[axis]-j))
            if piece:
                out[pos]=out.get(pos,0)+piece
    return out


if __name__=="__main__":
    peak=0
    for i,j in product(range(-10,11),repeat=2):
        a,b=Q(i,3),Q(j,5)
        start={(0,0):Q(1)}
        end=deposit(deposit(start,0,a),1,b)
        assert sum(end.values())==1 and min(end.values())>0
        assert sum(v*m for (u,v),m in end.items())==a*b
        peak=max(peak,max(abs(v) for u,v in end))
    print("441 positive interpolations, largest vertical site",peak)
    half=deposit({(0,0):Q(1)},0,Q(1,2))
    back=deposit(half,0,Q(-1,2))
    assert sum(m*m for m in half.values())==Q(1,2)
    assert back=={(-1,0):Q(1,4),(0,0):Q(1,2),(1,0):Q(1,4)}
    print("undoing two half steps",back)
