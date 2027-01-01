"""Minimum states for whole packets and one positively represented zero."""
from itertools import product
from length_overlap import totals
from compare_memory import minimum


def states(N,K):
    return minimum(N,K)+N-K+2


def step(s,N,K):
    m,r=s
    def delta(c):
        j=m+(N if c=="Z" else 1)
        if j>2*N:
            raise ValueError("outside the promise")
        if c=="Z":
            if r=="Z":
                return "equal"
            u="Z"
        elif r in ("Z",None):
            u=r
        else:
            u=(r-(c=="+"))%K
        d=2*N-j
        if not d:
            return "equal" if u==0 else "different"
        if (u=="Z" and d<K-1) or (isinstance(u,int) and u>d):
            u=None
        return j,u
    return delta


def stream(n,z,reverse):
    N=sum(totals(n))
    T=totals(n)[1]
    if z is None:
        return (0,0,0,1)
    a=(T-2**n+1)//2+z
    return ((T-a,a) if reverse else (a,T-a))+(N-T,0)


def test(n):
    N=sum(totals(n))
    K=2**n
    letters="+-.Z"
    start=(0,totals(n)[1]%K)
    seen=set()
    def walk(x):
        if not any(x):
            return start
        if x in cache:
            return cache[x]
        possible=set()
        for i,v in enumerate(x):
            if v:
                t=walk(x[:i]+(v-1,)+x[i+1:])
                assert isinstance(t,tuple)
                possible.add(step(t,N,K)(letters[i]))
        assert len(possible)==1
        cache[x]=possible.pop()
        seen.add(cache[x])
        return cache[x]
    cache={}
    values=list(range(K))+[None]
    for a,b in product(values,repeat=2):
        x=tuple(i+j for i,j in zip(stream(n,a,False),stream(n,b,True)))
        assert walk(x)==("equal" if a==b else "different")
    assert len(seen)+1==states(N,K)
    return len(cache)+1


if __name__=="__main__":
    for n in (1,2,3,4,8,12):
        N=sum(totals(n))
        count=states(N,2**n)
        assert count==2**n*(2*N-2**n+2)+N+1
        print("n, full size, states, bits, tested prefixes",n,N,count,(count-1).bit_length(),
              test(n) if n<=3 else "-")
