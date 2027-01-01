"""Find the least total weight under a gain cap by filling small histogram bins."""
from fractions import Fraction as Q


if __name__=="__main__":
    d=Q(1,4)
    for a in [Q(0),d/2,9*d/10]:
        cap=2/(d*d-a*a)
        n=100
        h=d/n
        widths=[((j+Q(1,2))*h,h) for j in range(n)]
        residual=Q(1)
        total=Q(0)
        for u,w in sorted(widths,reverse=True):
            m=min(cap*w,residual/u)
            residual-=u*m
            total+=m
        assert residual==0 and total==2/(d+a)
        print("peak, minimum absolute weight",cap,total)
