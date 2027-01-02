"""Independent nearest sample and exclusion scan on infrared flux."""
from fractions import Fraction as F
import sys
from optical_infrared import inputs, fixture, chosen, prediction
from optical_prediction import synthetic


def secondary(ir):
    def f(v):
        return min(ir,key=lambda a:abs(a[0]-v))[1]
    scores = [(y/(f(x*.99)+f(x*1.01)),x) for x,y in ir if 9350<=x<=10090]
    x = min(scores)[1]
    y = min((a,b) for a,b in scores if abs(b-x)>=.008*x)[1]
    return sorted((x,y),reverse=True)


if __name__=="__main__":
    if sys.argv[1:]==["--fits"]:
        name,v,ir = inputs(sys.stdin.buffer.read(2000001))
    else:
        assert len(sys.argv)==1
        name,v,ir = "synthetic",synthetic(),fixture()
    w = chosen(v,ir)
    assert secondary(ir)==w[3:]
    assert ir[0][0]<9350*.99 and ir[-1][0]>10090*1.01
    b,g,h,p,q = [1/F(x) for x in w]
    assert prediction(w)==[p/(g-b)-1,q/(h-b)-1]
    print(name,"independent search, flanks and reciprocal predictions checked")
