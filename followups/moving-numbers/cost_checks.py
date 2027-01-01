"""Check the eight-row rank reduction and the extremal packet directly."""
from fractions import Fraction as Q
from speed_cost import gain
from speed_rank import matrix, det
from one_stock import stock


if __name__=="__main__":
    x=[-Q(1,8)+Q(i,2) for i in range(-1,7)]
    assert det(matrix(x))==-3584
    def coef(t):
        return (4*t+1)/(8*t*(t+1)*(t-Q(1,2)))
    assert coef(x[1])==coef(x[3])
    assert 1/(x[3]-Q(1,2))-1/(x[1]-Q(1,2))==Q(64,15)
    worst=0
    for i in range(-40,41):
        t=Q(i,8)
        assert sum(m*(t+k)*gain(t+k) for m,k in stock())==1
    for top,bottom in ((x[1],x[3]),(x[3],x[1])):
        a=(top+bottom)/2
        d=(top-bottom)/(top+bottom)
        for b in (-300,0,5,500):
            mean=0
            for y in (-1,1):
                for m,k in stock():
                    u=k+a*(1+d*y)
                    mean+=m*gain(u)*(y+b*u)/2
            worst=max(worst,abs(mean-b))
            assert abs(mean-b)==Q(32,15)
    print("rank determinant",det(matrix(x)),"attained error",worst)
