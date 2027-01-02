"""Geometry of the late gap, using a convergent heat sum for illustration."""
from ring_first_meeting import continuum


def triangle(gaps,u):
    assert min(gaps)>0 and abs(sum(gaps)-1)<1e-12
    s = sum(continuum(x,u,True) for x in gaps)
    z = sum(continuum(x,u,False) for x in gaps)
    return 1-s/4+z/8,1-3*s/16-z/16,(s-3*z)/2


if __name__ == "__main__":
    for x in (1/3,1/4,1/8,1/16,1/32,1/64):
        gaps = x,(1-x)/2,(1-x)/2
        u = x/8
        i,a,two = triangle(gaps,u)
        assert abs(a-i-two/8)<1e-12 and 0<two<1
        print("near fraction, scaled wait, I, A, gap",x,u,i,a,a-i)
