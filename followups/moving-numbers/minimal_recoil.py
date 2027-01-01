"""The sharp box gain for arbitrary represented values of bounded magnitude."""
from math import expm1, log


def optimal(d,B,t):
    beta=1/(1+B)
    C=expm1((1+beta)*log(d))/expm1(beta*log(d))
    a=C+(1-C)*t**(-beta)
    b=C+(1-beta)*(1-C)*t**(-beta)
    return C,t*a,a,b


if __name__=="__main__":
    count=0
    for d in (.01,.1,.4,.75,.99):
        for B in (0.,.25,1.,2.,7.,40.):
            prev=0.
            for j in range(101):
                t=d+(1-d)*j/100
                C,z,a,b=optimal(d,B,t)
                assert prev<z and 0<a<=b+1e-13
                assert abs(max(a,b+B*abs(b-a))-C)<1e-11
                if j==0:
                    assert abs(z-d*d)<1e-13
                prev=z
                count+=1
            assert abs(z-1)<1e-13
            if d==.1:
                print("value radius, sharp box gain",B,round(C,6))
    print("inverse profile tests",count)
