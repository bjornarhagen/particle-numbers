"""A physical role picks the copied parent. Uniform parent selection erases the signal."""
from fractions import Fraction as F
from itertools import product
from ring_hidden_family import family
from ring_anonymous_probe import signal


def direct(a,b,copy_right):
    result = F(0)
    for i,j in product(range(5),repeat=2):
        for k,p in ((i,1-copy_right),(j,copy_right)):
            matches = [t for t,x in enumerate((i,j)) if x==k]
            if 0 in matches:
                result += a[i]*b[j]*p/len(matches)
    return result


if __name__=="__main__":
    for s in (0,1):
        t = family(s)
        for i,j,k,l in product(range(1,5),repeat=4):
            r,v = t[i][j],t[k][l]
            assert direct(r,v,1)==signal(t,(i,j),(k,l))
            assert direct(r,v,F(1,2))==F(1,2)
    print("512 role comparisons and symmetric controls checked")
