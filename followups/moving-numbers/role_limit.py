"""Three sequential clean readings. Use log(2) units for the third receiver's x."""
from fractions import Fraction as Q
from itertools import product
from driver_recoil import interact
from packet_shear import blank, first, express
from copy_views import probe


def mixed(driver,steps):
    # steps[j] is n_j*x_j divided by log(2). All receiver y start at zero.
    assert sum(steps)==0
    d=list(driver)
    out=[Q(0) for s in steps]
    for j,s in enumerate(steps):
        for i,(m,u,v) in enumerate(d):
            out[j]+=m*u*v
            d[i]=m,u*Q(2)**(-s),v*Q(2)**s
    assert d==driver
    assert len(set(out))==1
    return out[0]


def read(d):
    s,p=probe(d,blank(),0,1,1)
    assert s==d
    s,a=probe(s,blank(),1,0,1)
    assert s==d
    t=mixed(s,[1,-3,2])
    return first(p),first(a),64*(t-first(a)*first(p))


if __name__=="__main__":
    count=0
    for a,b in product([Q(k,3) for k in range(-12,13)],repeat=2):
        left,right,d=initial=express(a,2),express(b,-1),blank()
        left,d=interact(left,d,"horizontal",1)
        right,d=interact(right,d,"shear",1)
        assert read(d)==(a*b,a,b)
        right,d=interact(right,d,"shear",-1)
        left,d=interact(left,d,"horizontal",-1)
        assert (left,right,d)==initial
        count+=1
    print("signed pairs, three readings, full reset",count)
