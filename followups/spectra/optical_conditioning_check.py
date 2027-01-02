"""Verify the analytic extremal corners, including exact, nonuniform inputs."""
from fractions import Fraction as F
from itertools import product
from optical_conditioning import box
from optical_calibration import cross


if __name__=="__main__":
    for v in [(100,85,64,53),(21,17,9,1),(20,19,18,17)]:
        for h in (F(1,400),F(1,100)):
            a,b,c,d = v
            l,r = 1-h,1+h
            # R increases as the central gap opens and the outer gaps close.
            lo,hi = box(v,h)
            assert lo==cross((a*r,b*l,c*r,d*l))
            assert hi==cross((a*l,b*r,c*l,d*r))
            for offsets in product((-1,0,1),repeat=4):
                y = [x*(1+t*h) for x,t in zip(v,offsets)]
                assert lo<=cross(y)<=hi
    try:
        box((100,99,80,70),F(1,100))
    except ValueError:
        print("six exact grids checked, overlap rejected")
    else:
        raise AssertionError
