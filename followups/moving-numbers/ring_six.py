"""Independent expansion by blocks of particles with one common uniform origin."""
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations_with_replacement,product
from math import comb
from ring_packet import diff, counts, signals, packet


def collide(x,y):
    if not x:
        return (y,)
    if not y:
        return (x,)
    if x==1:
        return (0,) if y==1 else (5-y,)
    return (x,) if y==1 else (0,1,5-x)


def norm(block):
    d=min(p for x,p in block)
    return tuple(sorted((x,p-d) for x,p in block))


def initial(word):
    return tuple(sorted(((("IABC".index(x),0),) for x in word)))


def changes(blocks):
    # Integer rates, doubled. External contacts carry 1/n, internal carry 1.
    members=[(j,h,x,p) for j,b in enumerate(blocks) for h,(x,p) in enumerate(b)]
    for j,(r,i,x,p) in enumerate(members):
        for s,h,y,q in members[:j]:
            if r==s and p!=q:
                continue
            left=tuple(b for z,b in enumerate(blocks) if z not in (r,s))
            stay=tuple((w,t+(p-q if z==s else 0)) for z,g,w,t in members
                       if z in (r,s) and (z,g) not in ((r,i),(s,h)))
            for branch,z,rate in (((),0,-2),(collide(x,y),int(min(x,y)<2),1),
                                  (collide(y,x),int(min(x,y)<2),1)):
                extra=branch if rate>0 else (x,y)
                b=norm(stay+tuple((u,p) for u in extra))
                yield tuple(sorted(left+(b,))),rate,z,int(r==s)


def moves(blocks,signed):
    for j,b in enumerate(blocks):
        if len(b)==1:
            continue
        for h,(x,p) in enumerate(b):
            if signed and x<2:
                continue
            if not signed:
                yield blocks,-2
            for d in (-1,1):
                rate=d*(1 if x==2 else -1) if signed else 1
                new=norm(b[:h]+b[h+1:]+((x,p+d),))
                yield tuple(sorted(blocks[:j]+blocks[j+1:]+(new,))),rate


def expansion(n):
    @lru_cache(None)
    def series(bs,c,v,u):
        # Scaled by 2^(c+v+u) n^c. v signed hops, u unbiased hops.
        if not c:
            return (int(v+u==0),)
        if c==1:
            return last(bs,v,u)
        ans=[0]*(c+1)
        if v:
            for b,r in moves(bs,True):
                for j,x in enumerate(series(b,c,v-1,u)):
                    ans[j]+=r*x
        if u:
            for b,r in moves(bs,False):
                for j,x in enumerate(series(b,c,v,u-1)):
                    ans[j]+=r*x
        for b,r,z,inside in changes(bs):
            r*=n if inside else 1
            for j,x in enumerate(series(b,c-1,v,u)):
                ans[j+z]+=r*x
        return tuple(ans)

    @lru_cache(None)
    def last(bs,v,u):
        if v+u:
            val=0
            if v:
                val+=sum(r*last(b,v-1,u)[1] for b,r in moves(bs,True))
            if u:
                val+=sum(r*last(b,v,u-1)[1] for b,r in moves(bs,False))
        else:
            parts=[(i,x,p) for i,b in enumerate(bs) for x,p in b]
            val=2*sum(n*int(p==q) if r==s else 1 for j,(r,x,p) in enumerate(parts)
                      for s,y,q in parts[:j] if min(x,y)<2)
        return (-val,val)

    def value(word,c):
        return tuple(F(x,64*n**c) for x in series(initial(word),c,2,4-c))
    def clear():
        series.cache_clear()
        last.cache_clear()
    value.clear=clear
    return value


def choose(x,r):
    # Integer-valued polynomial, including negative arguments.
    return comb(x,r) if x>=0 else (-1)**r*comb(r-1-x,r)


def basis(x,t):
    val=1
    for y,z in zip(x,t):
        val*=choose(y,z)
    return val


def polynomials(n):
    # Values in units 1/(64 n^3), separately for three and four contacts.
    read=expansion(n)
    out={}
    for size in range(2,6):
        for s in combinations_with_replacement("IABC",size):
            w="".join(s)
            x=counts(w)
            i,a,b,c=x
            row=[]
            for r in (3,4):
                y=read(w,r)
                l=diff(y,read(packet(i+a,0,b,c),r))[3]
                h=signals(diff(y,read(packet(i,a,b+c,0),r)))[1]
                row.extend((l*64*n**3,h*64*n**3))
            for t,v in out.items():
                z=basis(x,t)
                if z:
                    for j in range(4):
                        row[j]-=z*v[j]
            if any(row):
                assert all(z.denominator==1 for z in row)
                out[x]=tuple(map(int,row))
    read.clear()
    return out


def evaluate(table,x):
    y=[0]*4
    for t,v in table.items():
        z=basis(x,t)
        for j in range(4):
            y[j]+=z*v[j]
    return y


def interp(tables,n,x):
    ys=[evaluate(t,x) for t in tables]
    return [F((n-6)*(n-7),2)*a
            -(n-5)*(n-7)*b+F((n-5)*(n-6),2)*c for a,b,c in zip(*ys)]


def light(n,H,a):
    return F(a*H*(H-1)*(8*n+33*H-28),4)-2*H*a*(a-1)


def heavy(n,H,a,b,c):
    q=H-2
    return -b*c*(84*n*n+87*n+F(1631*n*q,2)+1645*q*q+160*q+(30*n+91*q-13)*a)


if __name__=="__main__":
    tables=[polynomials(n) for n in (5,6,7)]
    print("nonzero basis terms",*[len(t) for t in tables])
    tests=0
    for n in range(5,13):
        for H,a,c in product(range(6),repeat=3):
            if H+a+c>5:
                continue
            b=H-c
            L=6*n+19*(H-2)
            u,_,v,_=interp(tables,n,(H-a,a,b,c))
            assert u==0 and v==64*light(n,H,a),(n,H,a,c,u,v,64*light(n,H,a))
            _,u,_,v=interp(tables,n,(L-a,a,b,c))
            assert u==0 and v==64*heavy(n,H,a,b,c),(n,H,a,c,u,v,64*heavy(n,H,a,b,c))
            tests+=2
    print("polynomial identities on simplex nodes",tests)
