"""Three windows, with the same fixed median for all admissible carrier rows."""
from fractions import Fraction as Q
from itertools import product
from carrier_error import high
from median_view import three, read


if __name__=="__main__":
    space=Q(36,30**2)
    mixed=2*high(Q(1,90))
    reaction=2*Q(261,1600)*Q(20,24)**2
    raw=1440000*Q(24,20)**2
    noise=2*raw*Q(5,10**8)
    total=space+mixed+reaction+noise
    assert total<Q(48,100)
    print("gain before median weights",raw)
    print("position, higher moments, reaction, sensor, total",
          *(float(q) for q in (space,mixed,reaction,noise,total)))
    # Treat the third, unreliable number as arbitrary.
    for a in range(-20,21):
        for j,u,v,w in product(range(3),(-1,1),(-1,1),(-100,0,100)):
            data=[a+u*total,a+v*total]
            data.insert(j,w)
            assert round(read(data,(1,1,1)))==a
    print("corrupted sample corners",41*3*2*2*3)
