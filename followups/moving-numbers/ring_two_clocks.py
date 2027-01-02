"""Two one-setting failures can coexist with a two-setting separator."""
from fractions import Fraction as F
from itertools import combinations
from ring_cubic import responses,curve,column
from ring_mixture import bound,imitate,weighted
from ring_threshold import witness


def coefficients(c):
    r,s,t,u=c
    return (r,3*(s-r),3*(t+r-2*s),u-3*t+3*s-r)


def det(rows):
    x,y,z=rows
    return sum(x[i]*(y[(i+1)%3]*z[(i+2)%3]-z[(i+1)%3]*y[(i+2)%3]) for i in range(3))


def score(a):
    x,y=responses(a,F(1,2)),responses(a,F(1))
    return tuple(p[2]-q[2]+q[0]/16 for p,q in zip(x,y))


def recover(qs,y):
    data=[coefficients(column(responses(0,q),0)) for q in qs]
    m=[r[1:] for r in data]
    v=[z-r[0] for z,r in zip(y,data)]
    result=[]
    for j in range(3):
        out=[r[:j]+(z,)+r[j+1:] for r,z in zip(m,v)]
        result.append(det(out)/det(m))
    return result


if __name__=="__main__":
    for q,r in ((F(1,2),F(7,10)),(F(1),F(1,2))):
        e,w=witness(q,r)
        print("single-setting collision",q,r,round(float(e),7))
    threshold=F(11149,100000)
    low=bound(score(0),6)
    high=-bound(tuple(-a for a in score(1)),6)
    assert high<threshold<low
    print("A upper, threshold, I lower",float(high),float(threshold),float(low))
    qs=(F(1,2),F(1),F(2))
    rows=[coefficients(column(responses(0,q),0))[1:] for q in qs]
    print("three-clock determinant",float(det(rows)))
    for errors,weights in (((0,F(1,2),1),(F(1,8),F(6,8),F(1,8))),
                           ((F(1,4),F(3,4)),(F(1,2),F(1,2)))):
        z=[weighted([curve(0,q,e) for e in errors],weights)[0] for q in qs]
        assert recover(qs,z)==[F(1,2),F(5,16),F(7,32)]
    print("two mixtures have the same three moments")
