"""Both absolute probabilities at fixed elapsed time, with labelled signed offsets."""
from itertools import product
from fractions import Fraction as F
from ring_serial import poisson
from ring_sign_change import intervals


def first_collision(n,d,depth):
    # Forward mass (integers) for first contact of each ordered triple.
    free={(sign,d,n//2):1 for sign in product((-1,1),repeat=3)}
    for _ in range(depth):
        new={}
        hits={}
        for (sign,x,y),m in free.items():
            u,v,w=sign
            for i,j in (((x-u)%n,(y-u)%n),((x+v)%n,y),(x,(y+w)%n)):
                if i*j and i!=j:
                    k=sign,i,j
                    new[k]=new.get(k,0)+m
                else:
                    if not i:
                        k=u,v,w,j
                    elif not j:
                        k=u,w,v,i
                    else:
                        k=v,w,u,-i%n
                    hits[k]=hits.get(k,0)+m
        yield hits
        free=new


def absolute(n,d,times):
    assert 0<d<n//2
    factors=[poisson(3*t,10**22) for t in times]
    depth=max(len(w) for w,v in factors)
    hit=first_collision(n,d,depth)
    totals={(a,t):0 for t in times for a in (0,1)}
    for a in (0,1):
        mass={}
        done=0
        for k,hits in enumerate(hit if a==0 else first_collision(n,d,depth)):
            for t,(w,den) in zip(times,factors):
                if k<len(w):
                    totals[a,t]+=done*w[k]*3**(depth-1-k)
            fresh={}
            done*=3
            for (u,v,x),m in mass.items():
                for j in (x,(x-u)%n,(x+v)%n):
                    if j==0:
                        done+=m
                    else:
                        key=u,v,j
                        fresh[key]=fresh.get(key,0)+m
            for (u,v,w,j),m in hits.items():
                for z in ((u,v) if a==0 else (-1,1)):
                    key=z,w,j
                    fresh[key]=fresh.get(key,0)+m
            mass=fresh
    for t,(w,den) in zip(times,factors):
        rem=1-sum(w)/den
        assert rem<F(1,10**14)
        yield t,[F(totals[a,t],16*3**(depth-1))/den for a in (0,1)],rem


if __name__=="__main__":
    times=(8,16,32)
    gaps=intervals(32,[4],times)
    for t,(i,a),rem in absolute(32,4,times):
        lo,hi=gaps[4,t]
        assert lo<=i-a<=hi
        print(t,float(i),float(a),float(i-a))
