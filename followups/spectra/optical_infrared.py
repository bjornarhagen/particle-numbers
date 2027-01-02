"""Use only three visible troughs to predict two held-out infrared locations."""
import sys
from math import exp
from fractions import Fraction as F
from optical_prediction import observed, select, synthetic
from optical_closure import minimum, toy


def chosen(visible,ir):
    v = select(visible)
    return [v[0],v[4],v[5]]+select(ir,infrared=True)


def fixture():
    centers = [6500*float(q) for q in toy()[3:]]
    return [(x,1-sum(.35*exp(-((x-c)/19)**2) for c in centers))
            for x in range(9150,10201)]


def prediction(w):
    b,g,h,p,q = map(F,w)
    return [b*v/(b-v)/u-1 for v,u in ((g,p),(h,q))]


def infrared_report(name,w):
    print(name,"IR to red ratios",*(f"{x/w[0]:.7f}" for x in w[3:]))
    e = prediction(w)
    print("signed prediction errors percent",*(f"{100*float(x):+.6f}" for x in e))
    a,b,c = minimum(w),minimum(w,skip_red=True),minimum(w,F(1,80))
    print("minimum percent, shared, without red, split",
          *(f"{100*float(x):.6f}" for x in (a,b,c)))
    print("point predictions, joint fit, split excluded",
          max(map(abs,e))<F(1,400),a<=F(1,400),c>F(1,400))


def inputs(raw):
    name,v = observed(raw)
    return name,v,observed(raw,infrared=True)[1]


if __name__=="__main__":
    if sys.argv[1:]==["--fits"]:
        name,v,ir = inputs(sys.stdin.buffer.read(2000001))
    else:
        assert len(sys.argv)==1
        name,v,ir = "synthetic",synthetic(),fixture()
    infrared_report(name,chosen(v,ir))
