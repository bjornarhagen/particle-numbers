"""Direct polynomial moment checks for translated, smoothable unit packets."""
from fractions import Fraction as Q
from math import comb, factorial


def moment(n,k):
    # Work with the centers. Common convolution preserves the first n vanishings.
    return sum((-1)**(n-j)*comb(n,j)*Q(2*j-n,4*n)**k
               for j in range(n+1))/2**n/factorial(k)


if __name__=="__main__":
    for n in (1,2,3,6,12,20,32):
        assert all(moment(n,k)==0 for k in range(n))
        assert moment(n,n)==Q(1,4*n)**n
        assert sum(comb(n,j) for j in range(n+1))==2**n
        print("order, first nonzero divided moment",n,moment(n,n))
