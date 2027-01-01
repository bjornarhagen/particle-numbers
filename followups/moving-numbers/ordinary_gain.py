"""An increasing lower bound for removing successively more moment shapes."""
from fractions import Fraction as Q


if __name__=="__main__":
    for m in (1,2,5,10,50,100,500,1000,10000):
        lower=64*(3*m+1)
        for j in range(101):
            s=Q(j,100)
            H=10*s**3-15*s**4+6*s**5
            assert s**3<=H<=1
            if m<=100:
                value=16*s**2*(1-s)**2*(1-H**2)**m
                assert value**3*lower<=64**3
        print("moments through, lower bound on cubed gain at lambda=1/64",2*m,lower)
