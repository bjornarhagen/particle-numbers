"""Two exposure settings remove the single-clock degeneracy in the ideal model."""
from fractions import Fraction as F
from math import comb
from clock_mimic import mix, tests


def drift(hist,setting):
    u,v,_=hist
    return v/(setting*u)


def region(n):
    # m1=m2=n recorded drops, exposure multipliers one and two.
    row=[comb(n,j) for j in range(n+1)]
    for k in range(2*n+1):
        lo,hi=max(0,k-n),min(n,k)
        weights=[row[x]*row[k-x]*(1<<x) for x in range(lo,hi+1)]
        normal=sum(weights)
        limit=lo-1
        tail=0
        for x,w in enumerate(weights,lo):
            if 20*(tail+w)>normal:
                break
            tail+=w
            limit=x
        assert 20*tail<=normal
        yield lo,limit


def binomial(n,p):
    a,b=p.numerator,p.denominator
    return [comb(n,j)*a**j*(b-a)**(n-j) for j in range(n+1)],b**n


def probability(n,law1,law2):
    (a,b,_),(c,d,_)=(law1,law2)
    x,u=binomial(n,b/(a+b))
    y,v=binomial(n,d/(c+d))
    numerator=0
    for k,(lo,limit) in enumerate(region(n)):
        numerator+=sum(x[k-j]*y[j] for j in range(lo,limit+1))
    return F(numerator,u*v)


if __name__=="__main__":
    count=0
    for r,policy in tests():
        assert drift(mix(r,policy,1),1)>drift(mix(r,policy,2),2)
        count+=1
    print("strict decreases",count)
    for policy in (((F(1),1),),((F(1,2),1),(F(1,2),3)),((F(1,2),F(1,4)),(F(1,2),4))):
        a,b=mix(1,policy),mix(1,policy,2)
        print("two readings",drift(a,1),drift(b,2))
        for n in (50,200,400):
            print(n,"power or size, expected preparations",round(float(probability(n,a,b)),6),
                  round(float(n/(1-a[2])+n/(1-b[2])),3))
