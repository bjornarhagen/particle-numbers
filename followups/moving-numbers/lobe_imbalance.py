"""Two unequal lobes at separation one. Compare minimax errors and reader budgets."""
from math import cos,log,pi
from itertools import product


def design(p,n,c):
    assert .5<p<1 and n>=1 and c>=1
    ratio=p/(1-p)
    return max(0.,(ratio**n-c)/(ratio**n-1))


def h(s,p,n,eta):
    r=p/(1-p)
    return -cos(pi*s)*(eta+(1-eta)*r**min(s,n))


def read(u,v,p,n,eta):
    if u==0:
        return -v*(1-eta)*log(p/(1-p))
    return v*(1+h(u,p,n,eta))/u


if __name__=="__main__":
    tests=0
    for p,n,c in product((.51,.55,.70), (1,3,6,10), (1,1.5,3,10,100)):
        eta=design(p,n,c)
        q=1-p
        seen=0.
        for j in range(-32*n,32*(n-1)+1):
            s=j/32
            assert max(abs(h(t,p,n,eta)) for t in (s,s+1))<=c+1e-9
            for b in (-7,0,3,7):
                y=sum(m*read(t,b*t+v,p,n,eta)/2
                      for m,t in ((p,s),(q,s+1)) for v in (-.625,.625))
                seen=max(seen,abs(y-b))
                tests+=1
        assert abs(seen-7*(p-q)*eta)<1e-9
    print("reader checks",tests)
    for p,n in ((.51,100),(.55,10),(.6,10),(.6,20)):
        print("p, gaps, exact budget, best error at budget 2 and B=7",
              p,n,round((p/(1-p))**n,6),round(7*(2*p-1)*design(p,n,2),7))
