"""Check cubic hiding and the common-root bound using bounded bin measurements."""
from bin_reader import measure
from math import sin
from cmath import exp
from random import Random


def gap(a,b):
    return sum(abs(x-y) for x,y in zip(a,b))


def hidden(b,t):
    return measure(2,.5,t,b,[(.5,s,-3*b*s) for s in (-.5,.5)])


if __name__=="__main__":
    for n in (4,8,16,32,64,128):
        b=1/n
        a=hidden(b,1)
        c=hidden(-b,1)
        d=gap(a,c)
        assert abs(d-abs(2*sin(b)-sin(2*b))/2)<1e-14
        print(n,"signal gap %.8g scaled %.8g"%(d,d/b**3))
    rng=Random(233)
    t=.1
    for _ in range(500):
        args=[]
        for i in range(2):
            b=rng.uniform(-1,1)
            z=measure(2,.75,t,b,[(.5,rng.uniform(-.75,.75),s) for s in (-1,1)])
            args.append((b,z))
        (p,a),(q,c)=args
        d=abs(exp(1j*t*p)-exp(1j*t*q))
        assert abs(sum(a))*d**3<=44*gap(a,c)+1e-13
    print("separation inequalities",500)
