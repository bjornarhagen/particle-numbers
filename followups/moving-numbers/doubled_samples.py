"""Simpler doubled exposures with no seed, plus a wrong-cell control."""
from itertools import product
from twin_exposures import read, recover
from blind_comparison import plus, B, C
from contact_reduction import contact


def sequence(x,t):
    z=plus(x,x)
    while z is not None:
        yield read(z)
        z=contact(z,t,t)


if __name__=="__main__":
    cases=0
    for x in product(range(6),repeat=4):
        w,u,v=read(x)
        i,a,s=recover((w,u,v))
        for l,r in product(sequence(x,2),sequence(x,3)):
            b,c=((q[2]-2*v)//3 for q in (l,r))
            assert b+c<=s
            if b+c==s:
                assert (i,a,b,c)==x
            cases+=1
    # On true B the second vessel fires the first vessel's cell by mistake.
    assert read(plus(B,B))==read(plus(C,C))
    assert read(contact(plus(B,B),2,2))==read(contact(plus(C,C),3,3))
    print("doubled snapshots, wrong cell reproduced",cases)
