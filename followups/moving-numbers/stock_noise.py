"""A rounded, nearly homogeneous cubic exposes the noise exponent."""
from math import sqrt


def value(x,y,d):
    return (d/28)*x**3/(x*x+y*y+d*d)


if __name__=="__main__":
    for d in (.2,.02,.002):
        m=0
        for i in range(-40,41):
            x=i*d/10
            for j in range(-40,41):
                y=j*d/10
                g=(value(x,y,d)+2*value(-x/2,-y/2,d))/4
                m=max(m,abs(g))
        eta=3*d*d/224
        assert m<=eta
        c=1/sqrt(2)
        defect=abs(value(c,c,d)-c*(value(1,0,d)+value(0,1,d)))
        lower=defect/(1+sqrt(2))
        assert lower>.06*sqrt(eta)/(2+2*sqrt(2))
        print("grid residual %.8g uniform ceiling %.8g distance lower bound %.8g"%(m,eta,lower))
