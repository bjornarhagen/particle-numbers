"""Two moment channels on internal R^2 x R^2. A lobe is (mass,U,V)."""
from itertools import product
from fractions import Fraction as Q


zero=(0,0)


def plus(a,b):
    return a[0]+b[0],a[1]+b[1]


def times(t,a):
    return t*a[0],t*a[1]


def seed(pair=zero,skew=1):
    tilt=(Q(skew,3),Q(-1,2))
    return [(Q(1,3),(1,2),plus(pair,times(2,tilt))),
            (Q(2,3),(-Q(1,2),-1),plus(pair,times(-1,tilt)))]


def view(packet):
    return tuple(sum(m*v[i] for m,u,v in packet) for i in range(2))


def cross(receiver,driver,mode,sign,k,l):
    # The driver is never decoded as a whole.
    r=receiver
    for w,_,(a,b) in driver:
        strength=sign*w
        if mode=="horizontal":
            r=[(m,plus(u,times(strength,(a,b))),v) for m,u,v in r]
        elif mode=="vertical":
            r=[(m,u,plus(v,times(strength,(a,b)))) for m,u,v in r]
        elif mode=="shear":
            r=[(m,(s,t),plus(v,times(strength,(a*s+k*b*t,b*s+(a+l*b)*t))))
               for m,(s,t),v in r]
        else:
            raise ValueError(mode)
    return r


def mult(x,y,k,l):
    return cross(cross(seed(),x,"horizontal",1,k,l),y,"shear",1,k,l)


if __name__=="__main__":
    count=0
    for k,l,roots in ((-1,0,()),(0,0,(0,)),(1,0,(-1,1)),(0,2,(0,2)),(-2,3,(1,2))):
        for a,p,b,q in product(range(-2,3),repeat=4):
            r=mult(seed((a,p),-2),seed((b,q),3),k,l)
            x,y=view(r)
            assert (x,y)==(a*b+k*p*q,a*q+b*p+l*p*q)
            for t in roots:
                assert x+t*y==(a+t*p)*(b+t*q)
            count+=1
    print("ordered input and rule cases",count)
