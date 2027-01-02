"""Use deterministic endpoints to handle arbitrary bounded observation errors."""
from fractions import Fraction as F
from ring_clock_laws import observe


def below(p,n,j):
    a,b=p.numerator,p.denominator-p.numerator
    term=b**n
    total=0
    for k in range(j):
        total+=term
        term,rem=divmod(term*(n-k)*a,(k+1)*b)
        assert rem==0
    return F(total,p.denominator**n)


def errors(x,y,n,j):
    assert 0<x<y<1 and 0<j<=n
    return 1-below(x,n,j),below(y,n,j)


def certify(n,d,e,t,h,x,y,m,j):
    data=observe(n,d,e,[t-h,t+h])
    a,b=data[t+h,0][1],data[t-h,1][0]
    assert a<x<y<b
    r,s=errors(x,y,m,j)
    assert max(r,s)<F(1,100)
    print("sites, placement, deadline, radius",n,d,e,t,h)
    print("endpoints",float(a),float(b),"launches, threshold, errors",m,j,float(r),float(s))


if __name__=="__main__":
    certify(32,8,16,170,1,F(".77601"),F(".80738"),3750,2971)
    certify(48,16,32,296,1,F(".71477"),F(".76460"),1700,1259)
