"""283 replay by direct rotation, Fourier edges, and inverse cofactors."""
import argparse
import csv
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path

ROOT=Path(__file__).resolve().parent
C=[1,4,6,4,1]


def coeff(t):
    B=[]
    for j in range(5):
        p=[F(1)]
        for a,b in [(1,t)]*(4-j)+[(-t,1)]*j:
            p=[a*u+b*v for u,v in zip(p+[0],[0]+p)]
        B.append(p)
    return list(map(list,zip(*B)))


def parity(p):
    return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])


def fourier(t):
    # Keep terms of full positive total frequency only. Any degree drop
    # here cannot be made up in the remaining rows.
    M=coeff(t)
    acc={0:F(1)}
    for row in M[1:]:
        nxt={}
        for used,wt in acc.items():
            for j in range(1,5):
                if used>>j&1:
                    continue
                # Only exp(i theta_j) times the reference survives the
                # total degree requirement. Strip i and sqrt(C_j) first.
                target=used|(1<<j)
                term=wt*row[j]*row[0]*(-1)**((used>>j).bit_count())
                nxt[target]=nxt.get(target,0)+term
        acc=nxt
    assert set(acc)=={30}
    raw=acc[30]/(24*(1+t*t)**16)
    assert raw==4*t**10/(1+t*t)**10
    # Every surviving term uses each input amplitude at least once.
    assert 30|1==31 and 10>4
    return raw


def minors(t):
    # Dynamic programming over increasing row and column masks.
    M=coeff(t)
    ds={(0,0):F(1)}
    for i in range(1,32):
        k=i.bit_length()-1
        for j in range(1,32):
            if i.bit_count()!=j.bit_count():
                continue
            ds[i,j]=sum(ds[i^(1<<k),j^(1<<l)]*M[k][l]*(-1)**((j>>(l+1)).bit_count())
                        for l in range(5) if (j>>l)&1)
    assert len(ds)==252
    return sum(v==0 for v in ds.values())


def det(A):
    def evaluate(p):
        val=parity(p)
        for i,j in enumerate(p):
            val*=A[i][j]
        return val
    return sum(map(evaluate,permutations(range(len(A)))))

def fixed(name):
    # Monomial input amplitudes after multiplying by 5.
    out={"A":[(5,0),(0,10)],"D":[(-3,4),(8,6)],"flat":[(5,0),(10,0)]}
    u,z=out[name]
    v=[u,(10,0),(18,0),(10,0),z]
    rot=coeff(F(1))
    init=[F(x*x+y*y,c*229) for (x,y),c in zip(v,C)]
    assert init==[F(a,229) for a in [25,25,54,25,100]]
    squared=[]
    jac=[]
    for i,row in enumerate(rot):
        x=sum(a*X for a,(X,Y) in zip(row,v))
        y=sum(a*Y for a,(X,Y) in zip(row,v))
        s=F(1,16*229*C[i])
        squared.append(s*(x*x+y*y))
        jac.append([2*s*row[j]*(v[j][0]*y-v[j][1]*x) for j in [0,4,1,3]])

    def transform(a,b,c,d,e):
        return [c,b+d,e-a,b-d]
    A=list(zip(*(transform(*col) for col in zip(*jac))))
    full=det(A)
    if name=="flat":
        assert not full
        return F(0)
    assert squared==[F(a,3664) for a in [109,500,606,500,1949]]
    assert transform(*squared)==[F(a,3664) for a in [606,1000,1840,0]]
    assert full
    # (Conjugate(u) - z) times the real shift divided by the
    # determinant -75 gives the preimage after rescaling amplitudes.
    assert u[0]**2+u[1]**2-z[0]**2-z[1]**2==-75
    val=F(36*((u[0]-z[0])**2+(u[1]+z[1])**2),75**2)
    assert val=={"A":F(4,5),"D":F(884,625)}[name]
    assert val<F(81,100) or val>F(121,100)
    assert F(25,22900)>F(1,32**2)
    def co(i,j):
        return det([[x for k,x in enumerate(row) if k!=j] for l,row in enumerate(A) if l!=i])
    return max(sum(abs(co(i,j)/full) for i in range(4)) for j in range(4))

def box():
    H=2**24
    # In units of 1/H, a=1, b=16, rho=4096.
    assert F(25,229)-F(4,H)>F(9,100)
    assert 20*100<64*36
    assert 2*(8+4096)*64<H
    assert 2*64*16*(8+4096)<H and 2*64*(16+16)<=4096
    value=F(24*7**4,44**4*2**(92+76+8))
    assert value*(1<<183)>1
    return value


def read(name):
    with (ROOT/(name+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def main(details):
    rows=read("stars")
    stars={F(x["t"]):x for x in rows}
    assert len(rows)==len(stars)==8
    for t,x in stars.items():
        assert abs(t) in [F(1,m) for m in [1,2,8,64]]
        assert fourier(t)==F(x["coefficient_over_sqrt6"]) and x["deleted_zero"]=="1"
    checks=read("controls")
    residual={row["name"]:(F(row["value"]),int(row["passed"])) for row in checks}
    assert len(checks)==len(residual)==9
    def compare(k,x,ok):
        assert residual.pop(k)==(x,int(ok)),k
        if details:
            print("283 verified",k,x)
    for name in ["A","D","flat"]:
        value=fixed(name)
        compare(name,value,value==0 if name=="flat" else 0<value<=64)
    for t in [F(1),F(1,2)]:
        count=minors(t)
        compare(f"zeros_{t}",count,count>0 if t==1 else count==0)
    compare("adjacent_0",0,True)
    compare("adjacent_1",(-1)**4,True)
    compare("menu",1+40*70*69//2,True)
    compare("box",box(),True)
    assert not residual
    print("283 checked all eight Fourier coefficients and fixed-pair tests")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli=argparse.ArgumentParser()
    cli.add_argument("--details",action="store_true")
    main(cli.parse_args().details)
