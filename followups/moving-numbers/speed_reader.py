"""Three means with a continuous change of decoder around zero."""
from itertools import product
from fractions import Fraction as Q
from one_stock import stock


def label(u):
    if u<=Q(7,16): return -1
    if u>=Q(9,16): return 3
    t=8*(u-Q(7,16))
    return -1+4*t**3*(10-15*t+6*t*t)


def observe(a,b,d):
    lobes=[]
    for (m,x),y in product(stock(),(-1,1)):
        u=x+a*(1+d*y)
        lobes.append((m/2,u,y+b*u))
    return tuple(sum(m*value(u,v) for m,u,v in lobes)
                 for value in (lambda u,v:u,lambda u,v:v,lambda u,v:v*label(u)))


def recover(a,p,t):
    if abs(a)<=Q(1,8): return t
    if abs(a)>=Q(1,4): return p/a
    w=8*abs(a)-1
    return (1-w)*t+w*p/a


if __name__=="__main__":
    runs=0
    worst=0
    eta=Q(1,32)
    for a,b,d in product([Q(j,64) for j in range(-24,25)]+[-100,100],
                         (-7,-1,0,2,7), (Q(-1,2),Q(1,7),Q(1,2))):
        x,p,t=observe(a,b,d)
        assert (x,p)==(a,a*b) and recover(x,p,t)==b
        for r,s,h in product((-eta,eta),repeat=3):
            error=abs(recover(x+r,p+s,t+h)-b)
            assert error<=4*(1+abs(b))*eta
            worst=max(worst,error)
            runs+=1
    assert worst==4*8*eta
    print("all error corners",runs,"worst",worst)
    print("zero times seven",observe(Q(0),7,Q(1,2)))
    print("one times zero",observe(Q(1),0,Q(1,2)))
