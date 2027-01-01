"""A finite square grid for testing the response of one three-position stock."""
from math import sqrt,log2


def budget(r,m,n,eta):
    # 2n by 2n cells. The origin is a grid node.
    e=eta+3*m*(r/n)**2/32
    j=max(0,int(log2(r*sqrt(2)*sqrt(m/(8*e)))))
    bound,k=min((4*e*(2**k-1)+m*r*r/2**k,k) for k in (j,j+1))
    return (2*n+1)**2,e,bound,k


if __name__=="__main__":
    for n in (8,32,128,512,2048):
        count,e,b,k=budget(1,1,n,1e-6)
        assert abs(b-min(4*e*(2**i-1)+1/2**i for i in range(36)))<1e-12
        print(count,"tests, halvings",k,"bound",round(b,8))
    # At high noise the tangent estimate alone is better than one halving.
    assert budget(1,1,8,1)[-1]==0
