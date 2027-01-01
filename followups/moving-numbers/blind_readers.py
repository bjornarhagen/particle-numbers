"""Exact discovery from a three-coordinate multiplication table with hidden basis."""
from fractions import Fraction as Q
from itertools import product
from math import lcm, isqrt
from split_readers import retaining


def solve(A,y):
    a=[[Q(v) for v in row]+[Q(z)] for row,z in zip(A,y)]
    n=len(a)
    for i in range(n):
        pivot=next((j for j in range(i,n) if a[j][i]),None)
        if pivot is None:
            raise ValueError("dependent vectors")
        a[i],a[pivot]=a[pivot],a[i]
        a[i]=[x/a[i][i] for x in a[i]]
        for j in range(n):
            if i!=j:
                a[j]=[x-a[j][i]*z for x,z in zip(a[j],a[i])]
    return tuple(row[-1] for row in a)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cubic_roots(c):
    # Rational root theorem after clearing denominators. Stop on unresolved irrational roots.
    rem=[-c[0],-c[1],-c[2],Q(1)]
    found=set()
    scale=lcm(*(v.denominator for v in rem))
    ints=[int(v*scale) for v in rem]
    low=next(abs(v) for v in ints if v)
    def divisors(n):
        return {d for j in range(1,isqrt(n)+1) if n%j==0 for d in (j,n//j)}
    candidates={Q(0)}|{Q(s*x,y) for s in (-1,1) for x in divisors(low) for y in divisors(ints[-1])}
    for t in sorted(candidates):
        while len(rem)>1 and sum(v*t**j for j,v in enumerate(rem))==0:
            found.add(t)
            for j in range(len(rem)-2,0,-1):
                rem[j]+=t*rem[j+1]
            rem=rem[1:]
    if len(rem)==1 or (len(rem)==3 and rem[1]**2<4*rem[0]*rem[2]):
        return sorted(found)
    raise ValueError("unresolved polynomial")


def infer(table):
    # Only the table enters the search. All vectors are in the displayed coordinates.
    E=[tuple(int(i==j) for j in range(3)) for i in range(3)]
    def mul(x,y):
        return tuple(sum(x[i]*y[j]*table[i][j][k] for i,j in product(range(3),repeat=2))
                     for k in range(3))
    for g in E:
        try:
            one=solve(list(zip(*(mul(g,x) for x in E))),g)
            square=mul(g,g)
            rows=[one,g,square]
            c=solve(list(zip(*rows)),mul(square,g))
        except ValueError:
            continue
        if any(mul(one,x)!=x or mul(x,one)!=x for x in E):
            continue
        result=[]
        for t in cubic_roots(c):
            w=solve(rows,(1,t,t*t))
            if all(dot(w,table[i][j])==w[i]*w[j] for i,j in product(range(3),repeat=2)):
                result.append(w)
        return result
    raise ValueError("no invertible cyclic coordinate")


def experiment(B,feedback):
    def teacher(a,b):
        u=tuple(dot(row,a) for row in B)
        v=tuple(dot(row,b) for row in B)
        return solve(B,retaining(u,v,feedback))
    e=[tuple(int(i==j) for j in range(3)) for i in range(3)]
    table=[[teacher(a,b) for b in e] for a in e]
    return table,teacher


if __name__=="__main__":
    for B in (((1,0,1),(1,1,-1),(1,0,2)),((2,1,-2),(-1,1,1),(1,-1,1))):
        for feedback,expected in ((0,(0,)),(Q(1,16),(-Q(1,4),0,Q(1,4))),(-Q(1,16),(0,))):
            table,teacher=experiment(B,feedback)
            ws=infer(table)
            truth={tuple(dot(col,(1,t,t*t)) for col in zip(*B)) for t in expected}
            assert set(ws)==truth
            print("feedback",feedback,"readers",len(ws),"ordinary vector",*B[0])
