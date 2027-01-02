"""Convex bounds for variable error and a rational matching mixture."""
from fractions import Fraction as F
from ring_cubic import responses, column, cut, curve, mix


def feature(a,q,c,x=1,y=2):
    return tuple(t+c*z for z,_,t in responses(a,q,x,y))


def chord(q,r,x=1,y=2):
    z,_,t=curve(1,q,0,x,y)
    u,_,v=curve(1,q,r,x,y)
    return (v-t)/(z-u)


def bound(c,depth=0):
    if depth==0:
        return min(c)
    return min(bound(z,depth-1) for z in cut(c,F(1,2)))


def certificate(q,r,depth=3):
    c=chord(q,r)
    i,a=(cut(feature(h,q,c),r)[0] for h in (0,1))
    return c,bound(i,depth),-bound(tuple(-t for t in a),depth)


def weighted(vs,ws):
    return tuple(sum(a*b for a,b in zip(col,ws)) for col in zip(*vs))


def imitate(q,r,e):
    # Match zero losses first, then use one extra component for two losses.
    i=curve(0,q,e)
    a=curve(1,q,e)
    z,y=[curve(1,q,j) for j in (0,r)]
    f=(i[0]-y[0])/(z[0]-y[0])
    b=weighted((z,y),(f,1-f))
    assert a[0]==b[0]==i[0]
    t=(i[2]-a[2])/(b[2]-a[2])
    weights=t*f,1-t,t*(1-f)
    assert min(weights)>=0
    assert weighted((z,a,y),weights)==i
    return weights


if __name__=="__main__":
    for q,r in ((F(1,2),F(1,4)),(F(1),F(1,4)),(F(1,2),F(1,2))):
        c,l,h=certificate(q,r)
        assert l>h
        print("q, r, slope, guaranteed gap",q,r,round(float(c),9),round(float(l-h),9))
    w=imitate(F(1),F(1,2),F(3,10))
    print("A mixture over e=0, 3/10, 1/2",*[round(float(x),10) for x in w])
    print("exactly matched I",*[round(float(x),10) for x in curve(0,F(1),F(3,10))])
