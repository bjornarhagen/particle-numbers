"""Independent free rotations, including separate angles for both modes."""
from random import Random
from math import cos,sin,sqrt,pi


def rotate(x,y,phase):
    return x*cos(phase)+y*sin(phase),y*cos(phase)-x*sin(phase)


if __name__=="__main__":
    rng=Random(226)
    err=0.
    mismatch=0
    for i in range(1000):
        value=rng.uniform(-1,1)
        measured=relative=0.
        for sign in (-1,1):
            p=sign+value
            radius=sqrt(2*(100+sign)-p*p)
            u,v=rotate(0,p,2*pi*rng.random())
            w,z=rotate(0,radius,2*pi*rng.random())
            gamma=(u*u+v*v+w*w+z*z)/2
            tag=1 if gamma>100 else -1
            assert tag==sign
            measured+=tag*(u*u+v*v-1)/4
            relative+=(u*w+v*z)/(2*radius)
        err=max(err,abs(measured-value))
        mismatch+=abs(relative-value)>1e-8
    assert err<1e-13 and mismatch==1000
    print("energy survived, phase readings changed",mismatch)
