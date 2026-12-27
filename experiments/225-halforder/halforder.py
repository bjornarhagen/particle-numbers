"""All-frequency half-order bounds from study 221. Run python run.py 225."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import ceil, factorial, floor, isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
Q,ANGLE,GRID,ROOT = 2**80,2**112,2**72,2**96
PERIOD = F(floor(F("4.8707084491")*2**40),2**40)
SHIFT = F("3e-11")
UP = 2*F("3.14160")*(1+SHIFT)
LCM = lcm(*range(1,54))
KEYS = ("X","Y","U")
CUTOFFS = (4,8,16,32,64)


def read(name):
    src = HERE/(name+".csv")
    if not src.exists():
        if name=="slopes":
            src = HERE.parent/"199-imaginary"/src.name
        else:
            filename = "bounds.csv" if name=="adjoint" else src.name
            src = HERE.parent/"221-adjoint"/filename
    with src.open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(name,labels,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(labels.split())
        writer.writerows(rows)


def phase(left):
    z = left/4
    series = [z**j/factorial(j) for j in range(33)]
    a = floor((sum(series[::4])-sum(series[2::4]))*ANGLE)
    b = floor((sum(series[1::4])-sum(series[3::4]))*ANGLE)
    u,v = ANGLE,0
    for _ in range(65):
        yield u,-v,-u,v
        u,v = (u*a-v*b)//ANGLE,(u*b+v*a)//ANGLE


@lru_cache(None)
def local(width):
    a,b = width.numerator,4*width.denominator
    den = b**36*factorial(36)
    powers = [(a**j)*(b**(36-j))*(factorial(36)//factorial(j)) for j in range(37)]
    return den,[[v*n**j for j,v in enumerate(powers)] for n in range(65)]


def scalar(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def traces(kappa,nu):
    functions = [(-kappa,1,0),(-nu,0,1)]
    l1 = [F(),F()]
    matrix = [[F() for j in KEYS] for i in KEYS]
    values = [[F(),F(),F()] for n in range(65)]
    right = -PERIOD
    pieces = sorted(read("traces"),key=lambda r:F(r["left"]))
    assert len(pieces)==79
    for piece in pieces:
        left,width = F(piece["left"]),F(piece["width"])
        assert left==right and abs(left)<=5 and 0<width<=F(1,8)
        assert int(piece["i"])+int(piece["j"])==78
        right += width
        rows = [[int(a) for a in piece[key].split()] for key in KEYS]
        assert all(len(r)==17 for r in rows)
        for i,f in enumerate(functions):
            l1[i] += width/Q*sum(abs(scalar(f,col))/(j+1) for j,col in enumerate(zip(*rows)))
        moments = [[sum(c*(LCM//(j+m+1)) for j,c in enumerate(row))
                    for m in range(37)] for row in rows]
        for i,j in product(range(3),repeat=2):
            matrix[i][j] += width*scalar(rows[i],moments[j][:17])/(LCM*Q**2)
        den,powers = local(width)
        scale = width/(2*Q*ANGLE*LCM*den)
        for n,signs in enumerate(phase(left)):
            coeff = [v*signs[m%4] for m,v in enumerate(powers[n])]
            for i,moment in enumerate(moments):
                values[n][i] += scale*scalar(coeff,moment)
    assert right==PERIOD
    records = []
    for n,components in enumerate(values):
        center = [F(floor(GRID*scalar(f,components)),GRID) for f in functions]
        term = F(1,ROOT)+SHIFT*(1+F(5*n,4))
        errors = [F(1+ceil(GRID*a*term/2),GRID) for a in l1]
        records.append((n,*center,*errors))
    return records,matrix,functions


def root(x,j=1):
    assert x>=0
    return F(isqrt(floor(x*ROOT**2))+j,ROOT)


def weight(n,j):
    return root(F(16,16+n*n),j)


def add(x,b,y):
    return [r+b*s for r,s in zip(x,y,strict=True)]


def trial(n,records,gram,functions,src):
    def full(f):
        return root(UP*sum(x*scalar(row,f) for x,row in zip(f,gram)))
    B,I = functions
    H = add(I,4,B)
    _,y,un,ey,eu = zip(*records[:n+1])
    x,ex = add(un,4,y),add(eu,4,ey)
    one = [1]+n*[2]
    down = [m*weight(j,0) for j,m in enumerate(one)]
    up = [m*weight(j,1) for j,m in enumerate(one)]
    def dot(t,v,w=down):
        return sum(a*b*c for a,b,c in zip(t,v,w,strict=True))
    def low(t,v,w):
        vals = [max(0,abs(a)-b) for a,b in zip(t,v)]
        return root(dot(vals,vals,w),0)
    b,h = src["eps_B"][1],src["eps_H_shared"][1]
    denom = low(y,ey,down)-b
    saved = {"denominator":denom}
    if denom<=0:
        return saved
    beta = -dot(x,y)/dot(y,y)
    z,e = add(x,beta,y),add(ex,abs(beta),ey)
    M = (full(H)+h)/denom
    L = root(dot(z,z),0)
    lower = L-root(dot(ex,ex,one))-h-M*(root(dot(ey,ey,one))+b)
    R = full(add(H,beta,B))
    tail = R*R-low(z,e,one)**2
    assert tail>=0
    maxvals = add([abs(a) for a in z],1,e)
    high = root(dot(maxvals,maxvals,up))
    def upper(total):
        return root(high**2+weight(n+1,1)*total)+h+abs(beta)*b
    limit = upper(tail)
    assert lower<=limit
    saved.update(beta=beta,L=L,M=M,full=R,tail=tail,lower=lower,upper=limit,
                 cost_low=src["numerator"][0]/limit,stress_low=src["numerator"][0]/upper(R*R))
    if lower>0:
        saved["cost_high"] = src["numerator"][1]/lower
    return saved


def controls(src,records,results):
    checks = []
    def test(name,gap):
        checks.append((name,F(floor(gap*ROOT),ROOT),int(gap>0)))
    inputs = {(int(r["freq"]),r["test"]):(F(r["lower"]),F(r["upper"]))
              for r in read("slopes") if r["moving"]=="1" and r["slabs"]=="16"}
    for n,label in product((0,4),("B","I")):
        j = 1+(label=="I")
        center = records[n][j]
        width = records[n][j+2]+src["eps_"+label][1]
        a,b = inputs[n,label]
        test(f"overlap_{label}{n}",width+(b-a)/2-abs(center-(a+b)/2))
        test(f"reverse_{label}{n}",abs(center+(a+b)/2)-width-(b-a)/2)
    u,v = inputs[0,"B"]
    assert u*v>0 and src["norm_B"][1]>=min(abs(u),abs(v))
    r = min(abs(u),abs(v))/src["norm_B"][1]
    test("strict_ratio_minus_one",root(1+(root(F(17,16),0)-1)*r*r,0)-1)
    for n,t in results.items():
        test("positive_"+str(n),t.get("lower",F(0)))
    first,last = results[4],results[64]
    if "cost_high" in last:
        test("cost_low",last["cost_low"]-F("1.54"))
        test("cost_high",F("1.84")-last["cost_high"])
        test("ratio",last["cost_low"]-F("1.30")*src["C0"][1])
        test("subtract",last["cost_low"]-last["stress_low"])
        if "cost_high" in first:
            test("width",first["cost_high"]-first["cost_low"]-last["cost_high"]+last["cost_low"])
    return checks


def main():
    src = {r["item"]:(F(r["lower"]),F(r["upper"])) for r in read("adjoint")}
    for key in ("kappa","nu","eps_B","eps_I","eps_H_shared"):
        assert src[key][0]==src[key][1]
    records,matrix,functions = traces(src["kappa"][0],src["nu"][0])
    results = {k:trial(k,records,matrix,functions,src) for k in CUTOFFS}
    bounds = [(k,name,F(floor(v*ROOT),ROOT),F(ceil(v*ROOT),ROOT))
              for k,row in results.items() for name,v in row.items()]
    save("modes","n B I eB eI",records)
    save("bounds","cutoff item lower upper",bounds)
    save("controls","test margin passed",controls(src,records,results))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
