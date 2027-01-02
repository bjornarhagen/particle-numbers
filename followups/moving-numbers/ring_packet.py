"""Literal terminal weight derivatives, integer recursion in twice the generator."""
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from blind_comparison import BINARY


def packet(i,a,b,c):
    return "I"*i+"A"*a+"B"*b+"C"*c


def counts(word):
    return tuple(word.count(j) for j in "IABC")


def edges(state,n,alpha=1,k=1,bias=1):
    # All rates here are doubled, including each order of a contact.
    for j,(x,p) in enumerate(state):
        for d in (-1,1):
            rate=alpha*(1+d*(0,0,bias,-bias)[x])
            if rate:
                u=state[:j]+state[j+1:]+((x,(p+d)%n),)
                yield tuple(sorted(u)),rate,0
        for h,(y,q) in enumerate(state[:j]):
            if p!=q:
                continue
            rest=state[:h]+state[h+1:j]+state[j+1:]
            for m in (BINARY[x][y],BINARY[y][x]):
                u=rest+tuple((z,p) for z in range(4) for _ in range(m[z]))
                yield tuple(sorted(u)),k,int(min(x,y)<2)


def engine(n,alpha=1,k=1,bias=1):
    @lru_cache(None)
    def row(s,r):
        if r==0:
            return (1,)
        out=[0]*(r+1)
        diag=0
        for t,rate,loss in edges(s,n,alpha,k,bias):
            diag+=rate
            for j,x in enumerate(row(t,r-1)):
                out[j+loss]+=rate*x
        for j,x in enumerate(row(s,r-1)):
            out[j]-=diag*x
        return tuple(out)

    def derivative(word,r):
        if not word:
            return (F(int(r==0)),)+(F(0),)*r
        kinds=tuple("IABC".index(z) for z in word)
        out=[0]*(r+1)
        for pos in product(range(n),repeat=len(word)-1):
            s=tuple(sorted(zip(kinds,(0,)+pos)))
            for j,v in enumerate(row(s,r)):
                out[j]+=v
        return tuple(F(z,n**(len(word)-1)*2**r) for z in out)
    derivative.clear=row.cache_clear
    return derivative


def diff(x,y):
    return tuple(a-b for a,b in zip(x,y))


def signals(row):
    return row[0],-sum(j*v for j,v in enumerate(row))-row[0]


def fifth(word,n,alpha=1,k=1,bias=1):
    i,a,b,c=counts(word)
    L,H=i+a,b+c
    D=F(alpha**2*k**3*bias**2,n*n)
    return D*b*c*(L-6*n-19*(H-2)),D*a*H*(L-H)/2


def baseline(word):
    i,a,b,c=counts(word)
    return packet(i+a,0,b+c,0)


if __name__=="__main__":
    cases=0
    for n,v,k,bias in [(5,1,1,1),(6,2,3,1),(5,2,1,F(1,2)),(5,1,1,0)]:
        read=engine(n,v,k,bias)
        for size in (1,2,3):
            for word in combinations_with_replacement("IABC",size):
                word="".join(word)
                for r in range(1,6):
                    z=diff(read(word,r),read(baseline(word),r))
                    assert sum(z)==0
                    if r<5:
                        assert not any(z)
                    else:
                        assert signals(z)==fifth(word,n,v,k,bias),(word,z,signals(z))
                    cases+=1
        read.clear()
        print("checked",n,v,k,bias)
    print("packet-order cases",cases)
