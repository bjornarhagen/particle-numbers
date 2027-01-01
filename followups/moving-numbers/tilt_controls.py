"""A direct check at the removable singularity and a displaced output."""
from math import exp,pi
from tilt_driver import run, emit
from packet_shear import first


if __name__=="__main__":
    for k in (pi/2,pi,2*pi):
        a,b,y=run(0.,1.,0.,1.,.125,k,2048)
        assert a==y==0 and abs(b-exp(k*k/16))<1e-10
        print("at zero k/pi, gain",round(k/pi,5),round(b,6))
    # Wrong frequency changes the answer without spoiling restoration.
    p,r,err=emit(0,7,128,2*pi)
    assert abs(first(r)-14)<2e-8 and err<2e-8
    print("double frequency",p,round(first(r),6))
    # Noncentered output. The copied invariant is correct, the source has changed.
    u,v,y=run(.5,3.5,0.,1.,.125,pi,128)
    assert abs(y-7)<1e-8 and abs(u-.5)>.1
    print("displaced output",round(y,6),round(u,6),round(v,6))
