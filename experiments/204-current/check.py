"""204. Independent verification from unnormalized integer mode products."""
from fractions import Fraction as F
from pathlib import Path
import csv
import sys


HERE = Path(__file__).resolve().parent


def check(name,head,rows):
    with (HERE/(name+".csv")).open() as stream:
        reader = csv.reader(stream)
        assert next(reader)==head.split()
        for a,b in zip(reader,rows,strict=True):
            assert a==list(map(str,b)),(a,b)


def add(*rows):
    return tuple(map(sum,zip(*rows)))


def times(k,p):
    return (k*p[0],k*p[1])


def product(a,b):
    x,y = a
    s,t = b
    return (x*s-y*t,x*t+y*s)


def star(a):
    return a[0],-a[1]


def rotate(a,n):
    for j in range(n%4):
        a = (-a[1],a[0])
    return a


def moments(rows):
    z = {d:(0,0) for d in range(-6,7,2)}
    shots = [z.copy() for _ in range(5)]
    J,K,dt,dtt = [z.copy() for _ in range(4)]
    for p,a in enumerate(rows):
        for q,b in enumerate(rows):
            m,n = 2*p-3,2*q-3
            h = m*m-n*n
            d = m-n
            v = product(a,star(b))
            assert h in (-8,0,8)
            for f,shot in enumerate(shots):
                shot[d] = add(shot[d],rotate(v,-f*h//8))
            J[d] = add(J[d],times((m+n)//2,v))
            K[d] = add(K[d],times(m*n,v))
            dt[d] = add(dt[d],rotate(times(-h,v),1))
            dtt[d] = add(dtt[d],times(-h*h,v))
    I = shots[0]
    N = I[0][0]
    p,g = J[0][0],K[0][0]
    for h in I:
        assert dt[h]==rotate(times(-2*h,J[h]),1)
        assert dt[h]==add(times(4,shots[1][h]),times(-4,shots[3][h]))
        assert dtt[h]==times(-h*h,add(times(4,K[h]),times(h*h,I[h])))
        assert dtt[h]==times(32,add(shots[1][h],shots[3][h],times(-2,I[h])))
    for h in range(-12,13,2):
        terms = [(j,h-j) for j in I if h-j in I]
        lhs = add(*(product(I[j],K[k]) for j,k in terms))
        rhs = add(*(add(product(J[j],J[k]),times(-j*k//4,product(I[j],I[k])))
                    for j,k in terms))
        assert lhs==rhs
    a,b,c = I[2],I[4],I[6]
    x,y,u = J[2],J[4],K[2]
    assert J[6]==(0,0) and K[4]==times(-3,b) and K[6]==times(-9,c)
    assert x==add(rotate(shots[1][2],1),rotate(shots[3][2],-1))
    assert times(2,y)==add(rotate(shots[1][4],1),rotate(shots[3][4],-1))
    assert u==add(times(3,a),times(-2,shots[1][2]),times(-2,shots[3][2]))
    s6 = add(times(-9*N,c),product(add(a,u),b),times(-2,product(x,y)))
    s2 = add(times(N,u),product(b,star(add(u,times(-7,a)))),
             times(-24,product(star(b),c)),times(-2,product(star(x),y)))
    assert s2==add(times(2*p,x),times(-g,a)) and s6==times(-g,c)
    return N,p,g,I,J,K,shots


def states():
    lists = [(6,3,2,1),(2,1,6,3),(1,2,3,6),(3,6,1,2),
             (0,2,1,0),(0,1,2,0),(1,4,1,0),(5,3,1,15)]
    waves = [[(k,0) for k in x] for x in lists]+[[(1,0),(0,1),(2,0),(0,-1)]]
    data = []
    for i,v in enumerate(waves):
        n,p,g,D,J,K,img = moments(v)
        data.append(img)
        pivot = 0
        if D[6]!=(0,0):
            for d in (2,4):
                if product(D[6],J[d])!=(0,0):
                    pivot = d
                    break
        if i<4:
            assert n==50 and p==[-110,50,110,-50][i]
            assert g==[346,154][i%2]
            assert [D[t] for t in (2,4,6)]==[(26,0),(15,0),(6,0)]
            assert K[2]==(54,0) and pivot==2
            assert J[2]==([-32,32,32,-32][i],0) and J[4]==(-9 if i<2 else 9,0)
        if i==6:
            assert all(add(J[d],D[d])==(0,0) for d in D)
        if i==7:
            assert pivot==4
        yield "state",i,F(p,n),F(g,n),pivot,*(F(s,n) for s in J[2]+J[4])
    assert data[4]==data[5]
    flags = [int(a==b) for a,b in zip(data[0],data[1])]
    assert flags==[1,0,1,0,1]
    yield "image","agree",*flags,"",""


def budgets():
    base = [F(1,2048),F(3,16384),F(1,8192),F(33,7*32768),F(1,3750)]
    assert base[3]==8*F(3*22,7*16)*F(1,32768)
    assert base[4]==F(8,200)**2/6
    yield "base",base
    for j,name in enumerate(("bins","angle","delay","rate","width")):
        altered = base[:]
        altered[j] *= (64 if j==4 else 8)
        yield name,altered
    yield "all",[v*(4 if j==4 else 2) for j,v in enumerate(base)]


def metrics(tag,e):
    mean,square = (F(11,5),F(173,25)) if tag=="A" else (F(1),F(77,25))
    edge = F(3,25)-e
    core = F(32,25)-4*e
    m = F(8,25)
    assert min(edge,core,m-6*e)>0
    K = e*(15+square+12*e)
    J = edge*e*(28+42*e+4*mean+square)+(F(13,25)+e)*K
    flat = (J+48*edge*core*e)/((m-6*e)*edge*core)
    avg = flat*m*F(275,156)
    return K/edge,J/(edge*core),avg,flat


def controls():
    yield from states()
    # x=cos(2θ) and cos(4θ)=2x²−1.
    assert [5*4,4*4,5*12,4*12]==[16+4,4+12,12+48,48]
    minimum = F(16,50)
    # Sum both tails by the ratio after combining Fourier factors.
    inverse = F(50,24)*(1-2*F(1,13))
    assert inverse==F(275,156)
    assert (6%12)==(-6%12) and 13>6+6
    margin = 1-F(6*22**2,13**2*7**2)
    assert margin>F(1,2)
    estimates = [m+F(2,2-1)+F(4,3-1) for m in (3,1)]
    yield "analytic","bounds",minimum,inverse,*estimates,13,12,margin
    for name,b in budgets():
        e = sum(2*v for v in b)
        flags = "".join("1" if metrics(s,e)[2]<k else "0" for s in "AB" for k in (1,2))
        yield "camera",name,*b,e,flags


def margins():
    # Expand the two product-error polynomials and independently
    # verify every threshold by its strict test and the next larger point.
    assert sum([9,F(82,100),F(318,100),2])==15
    assert sum([7,F(7*82,100),F(318,100),F(24*42,100),2])==28
    assert 1+7+2*2==12 and 7+7+24+2*2==42
    for name in "AB":
        def line(kind,e):
            k,j,a,b = metrics(name,e)
            return kind,name,e,k,j,a,b,*(int(y<z) for y in (a,b) for z in (1,2))
        yield line("trial",F(0))
        for d in [1000,640,512,400,320,300,256,200,128,100]:
            yield line("trial",F(1,d))
        yield line("camera",2*sum(next(budgets())[1]))
        for i,attr in [(2,"mean"),(3,"floor")]:
            for z in [1,2]:
                n = 0
                for step in [10000,1000,100,10,1]:
                    while n+step<=10000 and metrics(name,F(n+step,10**6))[i]<z:
                        n += step
                assert metrics(name,F(n,10**6))[i]<z<=metrics(name,F(n+1,10**6))[i]
                yield line(f"{attr}-{z}",F(n,10**6))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    check("margins","test ref epsilon BK BJ mean floor mean1 mean2 floor1 floor2",margins())
    check("controls","test id a b c d e f g",controls())
    if "--details" in sys.argv:
        print("Nine states, seven acquisition error budgets and eight winding thresholds")
    print("204 verified")
