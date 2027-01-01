"""Passive discrete probes on the reciprocal lattice. All arithmetic is integer."""
from itertools import product
from random import Random
from polynomial import prepare, encode, UNIT as M
from bounded import edge_kick


def nearest(n,d):
    v=(2*abs(n)+d)//(2*d)
    return -v if n<0 else v


def force(n,b):
    # edge_kick(n/b,24,20), with the same ties and no float operations
    u=min(abs(n),480*b)
    return nearest(u*(2304*b*b+u*u) * (-1 if n<0 else 1),13824*b**3)


def experiment(a,c,d,k,wait=0,scale=None,linear=False,offset=0):
    """Impulse at probe i is round((X_i-Y_i)/(M b)). X and Y are in subunits."""
    assert max(len(a),len(c))<=d+1 and max(sum(a),sum(c))<=k
    end=4*d+2*k+7
    T=end+wait+1
    b=scale if scale is not None else 1+k*T*(T+1)
    w=T+2*d+4+abs(offset)
    r=encode(a,-1,2*d+4)
    l=[i+offset for i in encode(c,1,2*d+4)]
    p,x=[[b*z for z in prepare(w,r,l,t)] for t in (-1,0)]
    v=[u-z for u,z in zip(x,p)]
    eyes=range(w-1,w+2*d+2)
    y=[0]*len(eyes)
    m=y.copy()
    momentum=sum(v)
    lost=None
    records=[]
    for t in range(T):
        for i in range(len(x)-1):
            h=x[i+1]-x[i]
            f=h if linear else b*force(h,b)
            v[i]+=f
            v[i+1]-=f
        for j,i in enumerate(eyes):
            q=nearest(x[i]-y[j],M*b)
            v[i]-=q
            m[j]+=q
        assert sum(v)+sum(m)==momentum
        x=[z+u for z,u in zip(x,v)]
        y=[z+u for z,u in zip(y,m)]
        if not linear and lost is None and any(
                (x[i]+z)%(M*b) for i,z in zip(eyes,y)):
            lost=t
        if t>=end:
            L=[u-z for u,z in zip(m[1:],m)]
            records.append((L[0],tuple(u-L[0] for u in L[1:])))
    return records,lost,b


def expected(a,c,d):
    vec=[0]*(2*d+1)
    for i,x in enumerate(a):
        for j,y in enumerate(c):
            vec[i+j]+=2*x*y
    return sum(a)+sum(c),tuple(vec)


def main():
    assert all(force(t*b,b)==edge_kick(t,24,20)
               for t in range(-500,501) for b in (1,7,60))
    n=0
    for a,c in product(product(range(3),repeat=2),repeat=2):
        values,lost,b=experiment(a,c,1,4,8)
        assert values==[expected(a,c,1)]*9 and lost is None
        n+=1
    print("degree one, nine read times each",n)
    rng=Random(112)
    for _ in range(32):
        a,c=([rng.randrange(4) for i in range(5)] for j in range(2))
        values,lost,b=experiment(a,c,4,15,5)
        assert values==[expected(a,c,4)]*6 and lost is None
    print("degree four, six read times each",32)
    a,c=(2,1),(1,2)
    values,lost,b=experiment(a,c,1,3,12)
    print("2+x times 1+2x, b, baseline and twice coefficients",b,values[0])
    assert values==[expected(a,c,1)]*13
    for u in (1,4,16,64,256,1024,b):
        values,lost,_=experiment(a,c,1,3,12,scale=u)
        print("strength denominator, first grid failure, correct readings",
              u,lost,values.count(expected(a,c,1)))
    values,lost,_=experiment((1,),(0,),0,1,90,scale=1)
    first=next((i,x) for i,x in enumerate(values) if x!=(1,(0,)))
    assert first==(81,(0,(1,)))
    print("1 times 0, b=1, first incorrect wait and signal",first)
    for shift,linear in [(1,False),(0,True)]:
        values,_,_=experiment(a,c,1,3,5,linear=linear,offset=shift)
        assert values==[(6,(4,2,2) if shift else (0,0,0))]*6
        print("one tick late, linear control",bool(shift),linear,values[0])


if __name__=="__main__":
    main()
