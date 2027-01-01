"""Independent moment tests on correlated nonuniform blanks and a finite reader test."""
from itertools import product
from fractions import Fraction as Q


def center(cloud):
    return tuple(sum(w*z[i] for w,*z in cloud) for i in (0,1))


def angle(cloud):
    a,b=center(cloud)
    return sum(w*(u-a)*(v-b) for w,u,v in cloud)/sum(w*(u-a)**2 for w,u,v in cloud)


if __name__=="__main__":
    seed=[(Q(1,3),-2,-2),(Q(1,6),0,1),(Q(1,2),Q(4,3),1)]
    assert center(seed)==(0,0)
    for a,b in product(range(-5,6),repeat=2):
        out=[(w,u+a,v+b*(u+a)) for w,u,v in seed]
        assert center(out)==(a,a*b)
        assert angle(out)-angle(seed)==b
    print("correlated blank bias",angle(seed))
    # The equations for a linear reader x*U + y*P + z*tilt on products.
    # Input spellings are themselves unrestricted product packets.
    allowed=[]
    labels=range(-2,3)
    for x,y,z in product(labels,repeat=3):
        def read(a,b):
            return x*a+y*a*b+z*b
        if all(read(a*b,c*d)==read(a,b)*read(c,d)
               for a,b,c,d in product(labels,repeat=4)):
            allowed.append((x,y,z))
    assert allowed==[(0,0,0),(0,1,0)]
    print("survivors on test grid",allowed)
