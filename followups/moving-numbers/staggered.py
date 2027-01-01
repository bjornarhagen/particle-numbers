"""Keep one of two checkerboard colors. The observer reads positions only."""
from itertools import product
from random import Random

from polynomial import UNIT, prepare, encode, conventional
from bounded import edge_kick


def sparse(a,b,degree,capacity,color=0,wrong=False):
    assert max(len(a),len(b))<=degree+1 and max(sum(a),sum(b))<=capacity
    d=2*degree+4
    r=encode(a,-1,d)
    l=encode(b,1,d)
    end=d+2*degree+2*capacity+3
    w=end+2*degree+4
    p,x=[prepare(w,r,l,t) for t in (-1,0)]
    record=[0]*(2*degree+2)
    for t in range(end+1):
        for k in range(-1,2*degree+1):
            if (t+(0 if wrong else k))%2==color:
                record[k+1]+=x[w+k+1]-x[w+k]
        y=[2*u-v for u,v in zip(x,p)]
        for i in range(2*w):
            f=edge_kick(x[i+1]-x[i],24,20)
            y[i]+=f
            y[i+1]-=f
        p,x=x,y
    assert all(u%UNIT==0 for u in record)
    return [(u-record[0])//UNIT for u in record[1:]]


def main():
    words=list(product(range(3),repeat=3))
    for a,b in product(words,repeat=2):
        expected=conventional(a,b,2)
        for color in [0,1]:
            assert sparse(a,b,2,6,color)==expected
    print("both colors",len(words)**2,"complete input pairs")
    for a,b in [([1],[0]),([2,2],[1]),([1,0,1],[1,2,2])]:
        correct=sparse(a,b,2,6)
        wrong=sparse(a,b,2,6,wrong=True)
        print(a,b,"checkerboard",correct,"uniform even",wrong)
        assert correct!=wrong
    rng=Random(10623)
    for _ in range(28):
        a,b=([rng.randrange(3) for j in range(7)] for i in range(2))
        c=conventional(a,b,6)
        assert sparse(a,b,6,14,0)==sparse(a,b,6,14,1)==c
    print("28 longer pairs passed both colors")


if __name__=="__main__":
    main()
