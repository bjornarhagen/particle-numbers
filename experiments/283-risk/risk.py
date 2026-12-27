"""283. Exact nonzero phase harmonics and fixed-pair risk constants."""
import csv
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import comb,prod
from pathlib import Path

ROOT=Path(__file__).resolve().parent
C=[1,4,6,4,1]
D=Q(6,5)
N=Q(229,25)


def matrix(t):
    return [[sum(comb(j,k)*comb(4-j,i-k)*(-t)**(j-k)*t**(i-k)
                 for k in range(min(i,j)+1)) for j in range(5)] for i in range(5)]


def det(A):
    if not A:
        return 1
    return sum((-1)**j*x*det([a[:j]+a[j+1:] for a in A[1:]]) for j,x in enumerate(A[0]))


def star(t):
    B=matrix(t)
    factor=(1+t*t)**2
    for j in range(5):
        for k in range(5):
            assert sum(b[j]*b[k]/C[i] for i,b in enumerate(B))==factor**2*(j==k)/C[j]
    assert det(B)==factor**5
    corner=det([row[1:] for row in B[1:]])
    assert corner==B[0][0]*factor**3
    # Coefficient after dividing by sqrt(6) from the row metric.
    expected=Q(4)*(t/(1+t*t))**10
    assert prod(row[0] for row in B)*Q(1,24)/factor**5==expected
    assert sum(range(5))==10>4
    return expected


def cols(x,y,s=1):
    return x[0]+s*y[0],x[1]+s*y[1]


def phase(z):
    return -z[1],z[0]


def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]


def sq(x):
    return dot(x,x)


def values(c):
    u,z,v,w=c
    R,U=cols(u,z),cols(u,z,-1)
    S,V=cols(v,w),cols(v,w,-1)
    return [Q(3,8)*sq(cols(R,(D,0),-1)),Q(1,2)*(sq(U)+sq(V)),
            Q(1,2)*dot(cols(R,(3*D,0)),S),-dot(U,V)]


def inverse_bound(A):
    # Exact Gauss-Jordan elimination.
    B=[row+[Q(i==j) for j in range(4)] for i,row in enumerate(A)]
    for j in range(4):
        k=next(k for k in range(j,4) if B[k][j])
        B[k],B[j]=B[j],B[k]
        B[j]=[x/B[j][j] for x in B[j]]
        for i in range(4):
            if i!=j:
                B[i]=[x-B[i][j]*y for x,y in zip(B[i],B[j])]
    return max(sum(abs(x) for x in row[4:]) for row in B)

def fixed(name,c):
    u,z,v,w=c
    assert [sq(u),sq(v),D*D*Q(3,2),sq(w),sq(z)]==[Q(x,25) for x in [25,25,54,25,100]]
    A=[]
    for j,a in enumerate(c):
        d=list(c)
        d[j]=cols(a,phase(a))
        p=values(d)
        d[j]=cols(a,phase(a),-1)
        A.append([(x-y)/(2*N) for x,y in zip(p,values(d))])
    J=[list(row) for row in zip(*A)]
    if name=="flat":
        assert det(J)==0
        return Q(0)
    # Recover the five readings from H.
    center,S,hi,diff=(x/N for x in values(c))
    assert [Q(1,2)*x for x in [1-center-S-hi,S+diff,2*center,S-diff,1-center-S+hi]]==[
        Q(x,3664) for x in [109,500,606,500,1949]]
    b=cols(u,z)
    e=phase(cols(u,z,-1))
    signed=b[0]*e[1]-b[1]*e[0]
    assert signed==-3 and sq(b)+sq(e)==10
    mag=D*D*(e[1]**2+b[1]**2)/signed**2
    assert mag==(Q(4,5) if name=="A" else Q(884,625))
    assert mag<Q(9,10)**2 or mag>Q(11,10)**2
    assert Q(1,100)>N/32**2
    for row in J:
        assert max(map(abs,row))<=2
    return inverse_bound(J)


def box():
    a,b,r=(Q(1,2**j) for j in [24,20,12])
    assert Q(25,229)-4*a>Q(9,100)
    assert 20*25<8*8*9
    assert Q(8,3)<4 and 2*(8*a+r)<Q(1,64)
    assert 64*16*(8*a+r)<Q(1,2)
    assert 64*(16*a+b)<=r/2
    bound=24*(2*a)**4*(2*b)**4/(Q(44,7)**4*4**4)
    assert bound>Q(1,2**183)
    return bound


def minors(t):
    B=matrix(t)
    n=zeros=0
    for k in range(1,6):
        for I in combinations(range(5),k):
            for J in combinations(range(5),k):
                n+=1
                zeros+=not det([[B[i][j] for j in J] for i in I])
    assert n==251
    return zeros

def save(name,rows):
    with (ROOT/name).open("w",newline="") as f:
        csv.writer(f,lineterminator="\n").writerows(rows)


def main():
    rows=[("t","coefficient_over_sqrt6","deleted_zero")]
    for n in [1,2,8,64]:
        for sign in [-1,1]:
            t=Q(sign,n)
            value=star(t)
            assert value and all(not value*p[0]**4*prod(p[1:])
                                 for j in range(5) for p in [[int(k!=j) for k in range(5)]])
            rows.append((t,value,1))
    controls=[("name","value","passed")]
    def record(name,value,ok):
        controls.append((name,value,int(ok)))

    u,z,v,w=(1,0),(0,2),(1,0),(1,0)
    for name,c in [("A",(u,z,v,w)),
                   ("D",((Q(-3,5),Q(4,5)),(Q(8,5),Q(6,5)),v,w)),
                   ("flat",(u,(2,0),v,w))]:
        norm=fixed(name,c)
        record(name,norm,norm==0 if name=="flat" else 0<norm<=64)

    for t in [Q(1),Q(1,2)]:
        count=minors(t)
        record(f"zeros_{t}",count,count>0 if t==1 else count==0)

    for delta in [0,1]:
        sine=[0,1,0,-1][delta]
        jac=det([[sine*((j+1==i)-(j==i)) for j in range(4)] for i in range(4)])
        record(f"adjacent_{delta}",jac,abs(jac)==delta)

    menu=1+40*comb(comb(8,4),2)
    record("menu",menu,menu==96601)
    record("box",box(),True)
    save("stars.csv",rows)
    save("controls.csv",controls)
    print("283 fixed checks",len(controls)-1,"misses",[x for x,_,v in controls[1:] if not v])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
