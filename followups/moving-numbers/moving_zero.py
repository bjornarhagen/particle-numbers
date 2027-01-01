"""Common linear sensor equations on finite grids using the even and odd levels."""
from fractions import Fraction as Q
from itertools import product
from carrier_pairs import rank


def equations(primitive,height):
    rows=[[v if not f else 0 for v,f in zip(height,primitive)]+[1]]
    for r in sorted(set(abs(f) for f in primitive if f)):
        rows.append([v if abs(f)==r else 0 for v,f in zip(height,primitive)]+[0])
        rows.append([int(f==r)-int(f==-r) for f in primitive]+[0])
    return rows


def valid(rows):
    return rank([r[:-1] for r in rows])==rank(rows)


if __name__=="__main__":
    count=0
    for a,b in product(range(-2,3),repeat=2):
        s=list(range(-3,4))
        f=[1+Q(x*x,4) for x in s]
        t=[x+Q(x**3,12) for x in s]
        left=equations([z-t[a+3] for z in t],f)
        right=equations([z-t[b+3] for z in t],f)
        assert rank([r[:-1] for r in left])==len(s)
        assert valid(left+right)==(a==b)
        count+=1
    print("monotone windows tested",count)
    # f=1 at each center, F is zero on disjoint pairs.
    c=equations([0,1,0,-1],[1,1,1,-1])
    d=equations([1,0,-1,0],[1,1,-1,1])
    assert valid(c+d)
    assert all(sum(r[:-1])==2*r[-1] for r in c+d)
    print("four-point exception with disjoint zeros verified")
