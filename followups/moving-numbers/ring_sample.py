"""Take independent uniform samples from two heavy populations."""
from itertools import product
from fractions import Fraction as F
from ring_walk import pair, after


def mix(x,y,response):
    b,c=x
    d,e=y
    return F((b*d+c*e)*response[0]+(b*e+c*d)*response[1],(b+c)*(d+e))


def recover(h1,h2,value,response):
    a,b=response
    return h1*h2*(2*value-a-b)/(a-b)


def standards(n,a,k,q):
    z=after(n,a,k,1,q)
    both=[pair(n,a,k,same,q) for same in (True,False)]
    return tuple(x*z if q else x+z for x in both)


if __name__=="__main__":
    packets=list(product(range(5),repeat=2))[1:]
    checks=0
    for n,q in product((3,4,5,6),(0,1,3)):
        response=standards(n,1,1,q)
        assert (response[0]<response[1])==bool(q)
        for x,y in product(packets,repeat=2):
            ans=recover(sum(x),sum(y),mix(x,y,response),response)
            assert ans==(x[0]-x[1])*(y[0]-y[1])
            checks+=1
    print("cross-packet recoveries",checks)
    for q in (0,1,3):
        r=standards(5,1,1,q)
        print("q (0 for means), like, opposite, mixture",q,*[round(float(v),8)
              for v in (*r,mix((3,1),(1,2),r))])
