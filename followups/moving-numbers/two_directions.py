"""Two preparations, one unordered contact in each, no end trigger."""
from itertools import product
from blind_comparison import coords, SIMPLE, plus, linear, words


def meter(x):
    w,u,v,_=coords(SIMPLE,x)
    return (4*v-w-3*u)//6


def chamber(x,y):
    z=linear(x,y)
    return plus(z,z)


def at(z,k):
    i,a,b,c=z
    assert 0<=2*k<=c
    return i+k,a+k,b+k,c-2*k


def decide(left,right):
    if left>0:
        return -1
    if right>0:
        return 1
    if left==right==0:
        return 0
    return None


if __name__=="__main__":
    total=0
    for t in range(2,7):
        pool=words(t,5)
        for x,y in product(pool.values(),repeat=2):
            l=chamber(x,y)
            r=chamber(y,x)
            le=meter(at(l,l[3]//2))
            re=meter(at(r,r[3]//2))
            assert le==-re and (le==0)==(x==y)
            assert (decide(le,re)==0)==(x==y)
            total+=1
    print("ordered terminal comparisons",total)
