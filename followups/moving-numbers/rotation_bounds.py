"""Rotation identity, independent of the choice of the scale update."""
from fractions import Fraction as Q


if __name__=="__main__":
    n=0
    for denominator in range(1,45):
        for j in range(denominator+1):
            x=Q(j,denominator)
            y=0
            carries=0
            for i in range(denominator):
                s=y+x
                carry=int(s>=1)
                z=s-carry
                if carry:
                    assert y-1+1==y and x+(y-1)==z
                else:
                    assert x+y==z
                carries+=carry
                y=z
            assert y==0 and carries==j
            n+=1
    print("exact rotation cycles",n)
    # A large reader can agree on every sampled rational argument on this grid.
    G=lambda x:x if (x*256).denominator==1 else x+10
    grid=[Q(i,16) for i in range(-16,17)]
    assert all(G(x*y)==G(x)*G(y) and G(x+y)==G(x)+G(y) for x in grid for y in grid)
    assert G(Q(1,7))-Q(1,7)==10
    print("off-grid discrepancy",10)
