"""Fifth derivatives with no absolute orientation tied to species."""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from ring_packet import counts,baseline,diff,signals
from ring_headings import spatial


def formula(i,a,b,c):
    l,h=i+a,b+c
    g=l+h-2
    return -F(b*c*g,2),F(a*((a-1)*g+h*(l-4*h+3)),4)


if __name__=="__main__":
    cases=0
    for n in (3,4,5,7):
        read=spatial(n)
        for m in (1,2,3):
            for s in combinations_with_replacement("IABC",m):
                w="".join(s)
                ref=baseline(w)
                for r in range(1,6):
                    z=diff(read(w,r),read(ref,r))
                    if r<5:
                        assert not any(z)
                    else:
                        assert tuple(n*n*t for t in signals(z))==formula(*counts(w))
                        if n==3 and any(z):
                            print(w,*[str(n*n*t) for t in signals(z)])
                    cases+=1
        read.clear()
    print("literal packet derivatives",cases)
