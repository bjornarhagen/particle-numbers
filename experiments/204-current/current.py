"""204. Direct current and winding bounds for three imperfect snapshots."""
import csv
from fractions import Fraction as Q
from pathlib import Path


HERE = Path(__file__).resolve().parent
BASE = [(6,3,2,1),(2,1,6,3)]
ZEROS = (Q(0),Q(0))
UNIT = (Q(1),Q(0))
I = (Q(0),Q(1))


def save(name,columns,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)


def mul(x,y):
    return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]


def scale(c,z):
    return z[0]*c,z[1]*c


def star(z):
    return z[0],-z[1]


def add(*z):
    return sum(x for x,y in z),sum(y for x,y in z)


def quotient(z,v):
    return scale(1/mul(v,star(v))[0],mul(z,star(v)))


def signals(vector):
    c = {m:(a if isinstance(a,tuple) else scale(a,UNIT))
         for m,a in zip((-3,-1,1,3),vector,strict=True)}
    norm = sum(mul(z,star(z))[0] for z in c.values())
    def coefficient(d,frame=0,power=0):
        s = ZEROS
        for m in c:
            n = m-d
            if n not in c:
                continue
            phase = (UNIT,I,scale(-1,UNIT),star(I))[(-frame*((m*m-n*n)//8))%4]
            weight = (1,Q(m+n,2),m*n)[power]
            s = add(s,scale(weight/norm,mul(phase,mul(c[m],star(c[n])))))
        return s

    def field(frame=0,power=0):
        return {d:coefficient(d,frame,power) for d in range(-6,7,2)}

    images = [field(f) for f in range(4)]
    D,J,K = images[0],field(power=1),field(power=2)
    mu,kap = J[0][0],K[0][0]
    assert D[0]==UNIT and J[0][1]==K[0][1]==0
    for d,v in D.items():
        dot = add(scale(4,images[1][d]),scale(-4,images[3][d]))
        dd = scale(32,add(images[1][d],images[3][d],scale(-2,v)))
        assert dot==scale(-2*d,mul(I,J[d]))
        assert dd==scale(-d*d,add(scale(4,K[d]),scale(d*d,v)))
    j,k = dict(J),dict(K)
    j[0] = k[0] = ZEROS
    assert j[6]==ZEROS
    a,b,c6 = D[2],D[4],D[6]
    u = add(scale(3,a),scale(-2,images[1][2]),scale(-2,images[3][2]))
    assert K[2]==u and K[4]==scale(-3,b) and K[6]==scale(-9,c6)
    S = {}
    for d in range(-12,13,2):
        value = ZEROS
        for e in D:
            h = d-e
            if h not in D:
                continue
            value = add(value,mul(D[e],k[h]),scale(-1,mul(j[e],j[h])),
                        scale(Q(e*h,4),mul(D[e],D[h])))
        S[d] = value
        assert value==add(scale(2*mu,j.get(d,ZEROS)),scale(-kap,D.get(d,ZEROS)),
                          scale(mu*mu,UNIT) if not d else ZEROS)
    assert S[2]==add(u,scale(-7,mul(star(a),b)),mul(b,star(u)),
                     scale(-24,mul(star(b),c6)),scale(-2,mul(star(j[2]),j[4])))
    assert S[6]==add(scale(-9,c6),mul(a,b),mul(b,u),scale(-2,mul(j[2],j[4])))
    pivot = 0
    if c6!=ZEROS:
        assert quotient(S[6],c6)==scale(-kap,UNIT)
        for d in (2,4):
            if j[d]!=ZEROS:
                assert quotient(add(S[d],scale(kap,D[d])),scale(2,j[d]))==scale(mu,UNIT)
                pivot = d
                break
    return images,J,K,pivot


def coefficients():
    records = {}
    vectors = [*BASE,*[v[::-1] for v in BASE],(0,2,1,0),(0,1,2,0),(1,4,1,0),(5,3,1,15),
               (1,I,2,star(I))]
    for index,x in enumerate(vectors):
        images,j,k,pivot = signals(x)
        records[index] = images,j
        if index<4:
            assert [images[0][d] for d in (2,4,6)]==[scale(Q(v,50),UNIT) for v in (26,15,6)]
            assert k[2]==scale(Q(54,50),UNIT)
            assert k[0]==scale(Q((346,154)[index%2],50),UNIT)
            sign = 1 if index<2 else -1
            assert j[0]==scale(sign*(Q(-11,5),Q(1))[index%2],UNIT)
            assert j[2]==scale(sign*Q((-32,32)[index%2],50),UNIT)
            assert j[4]==scale(sign*Q(-9,50),UNIT)
            assert pivot==2
        if index==6:
            assert all(j[d]==scale(-1,images[0][d]) for d in j)
        if index==7:
            assert pivot==4
        yield "state",index,j[0][0],k[0][0],pivot,*j[2],*j[4]
    assert records[4][0]==records[5][0]
    times = [int(records[0][0][f%4]==records[1][0][f%4]) for f in range(5)]
    assert times==[1,0,1,0,1]
    yield "image","agree",*times,"",""


def uncertainty(index="base"):
    base = [Q(1,4096),Q(1,32768),Q(1,65536),Q(1,32768),Q(1,200)]
    names = ["bins","angle","delay","rate","width"]
    x,a,d,r,w = [v*(2 if index=="all" else 8 if name==index else 1)
                 for name,v in zip(names,base)]
    return 2*x,6*a,8*d,8*Q(3,16)*Q(22,7)*r,32*w*w/3


def bound(i,e):
    aa,bb,cc,uu = Q(52,100),Q(30,100),Q(12,100),Q(108,100)
    p1 = (aa+bb)*e+e*e
    p2 = (7*bb+uu)*e+7*e*e
    p3 = (bb+cc)*e+e*e
    p4 = (Q(64,100)+2*Q(18,100))*e+2*e*e
    r6 = 9*e+p1+p2+2*p4
    r2 = 7*e+7*p1+p2+24*p3+2*p4
    mu,kap = [(Q(11,5),Q(173,25)),(Q(1),Q(77,25))][i]
    assert 0<=e<cc and 6*e<Q(8,25)
    bk = (r6+kap*e)/(cc-e)
    bj = (r2+4*mu*e+kap*e+(aa+e)*bk)/(2*(Q(16,25)-2*e))
    slope = bj+48*e
    return bk,bj,slope*Q(275,156)/(1-6*e/Q(8,25)),slope/(Q(8,25)-6*e)


def controls():
    yield from coefficients()
    # Polynomial and geometric-series identities behind the analytical cap.
    assert 3*3-4*12<0
    for x in (-2,-1,0,1):
        assert (5+4*x)*(1+3*x*x)==4+(x+1)*(12*x*x+3*x+1)
    floor = Q(4*4,50)
    powers = Q(-1,3)*Q(-1,2)**2
    mean = Q(50,(2**2-1)*(3**2-1))*(1+powers)/(1-powers)
    assert mean==Q(275,156)
    slopes = [abs(q)+Q(2,2-1)+Q(4,3-1) for q in (-3,1)]
    bins = [len({k%n for k in range(-6,7)}) for n in (13,12)]
    sinc = 1-Q(6*22,7*13)**2/6
    assert bins==[13,12] and sinc>Q(1,2)
    yield "analytic","bounds",floor,mean,*slopes,*bins,sinc
    for mode in ("base","bins","angle","delay","rate","width","all"):
        errors = uncertainty(mode)
        eps = 2*sum(errors)
        flags = "".join(str(int(bound(i,eps)[2]<z)) for i in range(2) for z in (1,2))
        yield "camera",mode,*errors,eps,flags


def margins():
    for i,label in enumerate("AB"):
        def row(kind,e):
            bk,bj,w,u = bound(i,e)
            return kind,label,e,bk,bj,w,u,int(w<1),int(w<2),int(u<1),int(u<2)
        for d in (0,1000,640,512,400,320,300,256,200,128,100):
            yield row("trial",Q(1,d) if d else Q(0))
        yield row("camera",2*sum(uncertainty()))
        for idx,kind in enumerate(("mean","floor"),2):
            for cap in (1,2):
                def ok(n):
                    return bound(i,Q(n,10**6))[idx]<cap
                lo,hi = 0,10001
                while lo+1<hi:
                    mid = (lo+hi)//2
                    if ok(mid):
                        lo = mid
                    else:
                        hi = mid
                assert ok(lo) and not ok(hi)
                yield row(f"{kind}-{cap}",Q(lo,10**6))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("margins","test ref epsilon BK BJ mean floor mean1 mean2 floor1 floor2",margins())
    save("controls","test id a b c d e f g",controls())
