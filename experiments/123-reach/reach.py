"""Bound early winding differences by exponentially weighted field estimates."""
from collections import Counter
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path
from typing import NamedTuple


HERE = Path(__file__).resolve().parent
H,D,G = F(1,16),F(1,40),F(3,50)
S = 2**80
PRIMARY = F(5,3)
RATIOS = tuple(map(F,("9/8","5/4","4/3","3/2","5/3","2","9/4","5/2","3","4","5")))
BOUNDS = ("study label k tick contrast cap chord_units rho triangle_rho energy triangle_energy "
          "passed triangle flat worst")
TESTS = ("study label k ratio stencil first previous jump valid triangle_valid constant_steps "
         "prefix last triangle flat worst target")
CONTROLS = "test weight chi lambda p coefficient_ok rho before after difference total inequality"
PULSE = tuple(t**3*(10-15*t+6*t*t) for j in range(128) for t in (F(min(2*j+1,255-2*j),128),))
MEAN = F(2,9)*sum(PULSE)/128
GAIN2 = F(11,5)**2/(F(2,9)*sum(t*t for t in PULSE)/128-MEAN**2)


class Operator(NamedTuple):
    chi: F
    lam: F
    p: F
    eta: F
    ok: bool


def data(name,study):
    with (HERE/(name+str(study)+".csv")).open() as f:
        yield from csv.DictReader(f)


def sqrt_up(t):
    y = isqrt(t.numerator*S*S//t.denominator)
    return y+int(y*y*t.denominator<t.numerator*S*S)


def good(chi,lam,p,b,w):
    return b*p>=lam*lam and b*chi*(1-D*D*lam/2)>=w and w*H*H>=b*D*D*chi*chi


@lru_cache(None)
def operator(r):
    chi = (r+1/r)/2
    eta = (r-1/r)/(2*H)
    lam = 1+2*(chi-1)/H**2
    p = lam*(1-D**2*lam/4)
    ok = (p>0 and 1-D*D*lam/2-D*D*chi/H**2>=0 and good(chi,lam,p,lam**2/p,eta**2))
    return Operator(chi,lam,p,eta,ok)


@lru_cache(80000)
def growth(r,cap):
    chi,lam,p,eta,ok = operator(r)
    assert ok
    J = F(3*cap,65536)
    base = lam**2/p
    triangle = (lam+J/2)**2/p
    b = triangle
    if J<4*lam:
        w = eta**2*4*lam/(4*lam-J)
        strong = max(base,w/(chi*(1-D*D*lam/2)))
        if good(chi,lam,p,strong,w):
            b = min(triangle,strong)
    return sqrt_up(D*D*b),sqrt_up(D*D*triangle),b==base


def step(total,rho):
    if total is None or rho>=S:
        return None
    return -((-total*(S+rho))//(S-rho))


@lru_cache(None)
def constants(r,k,n):
    # S equals (2^40)^2, so the energy scale cancels the squared chord scale.
    power = (1+D*G/2)**2*GAIN2/operator(r).p
    pulse = sum((r**(-2*j))*x**2 for j,x in enumerate(PULSE))/(1-r**-256)
    uniform = 1/(1-r**-2)
    angles = (n*sum(r**(-64*k-i)+r**(-64*k+i) for i in range(-64,64)))**2
    worst = (2*128*n*r**(-64*(k-1)))**2
    return tuple(t*power/4 for t in (pulse*angles,uniform*angles,pulse*worst))


def passes(t,total,units):
    return int(total is not None and t.numerator*total<t.denominator*units*units)


def sources(study):
    summaries = {r["case"]:r for r in data("trials",study)}
    assert set(summaries)==set("ABCD")
    caps = {j:[] for j in summaries}
    chords = {j:[2**40] for j in summaries}
    changes = {j:Counter() for j in summaries}
    for r in data("envelope",study):
        j = r["case"]
        assert int(r["tick"])==len(caps[j]) and int(r["safe_bits"])>=80
        assert r["bits"]==summaries[j]["bits"]
        caps[j].append(int(r["cap"]))
        chords[j].append(int(r["next_chord_units"]))
    for r in data("patches",study):
        assert int(r["unresolved"])==0
        changes[r["case"]][int(r["tick"])] += int(r["positive"])-int(r["negative"])
    for j,row in summaries.items():
        assert (int(row["certified"]) and int(row["safe_bits"])>=80 and int(row["unresolved"])==0
                and len(caps[j])==int(row["ticks"])==6000 and sum(changes[j].values())==int(row["winding"]))
    return caps,chords,changes


def compare(study,caps,chords,changes):
    k,first,combined = (6,967,1157) if study==119 else (8,1373,1591)
    for label,width,pos,neg,prior in (("AB",k,"A","B",first),("CD",k,"C","D",first),
                                     ("both",k+1,"AD","BC",combined)):
        # The RC and RD rings of 121 have the same caps and opposite windings.
        keys = pos+neg
        delta = 0
        limits = [(0,2**40,0)]
        for t in range(1,6001):
            delta += sum(changes[j][t] for j in pos)-sum(changes[j][t] for j in neg)
            limits.append((max(caps[j][t-1] for j in keys),min(chords[j][t] for j in keys),delta))
            if delta:
                break
        assert delta
        yield (study,label,width),prior,limits


def analysis(key,prior,limits,r,record):
    study,label,k = key
    first = len(limits)-1
    stencil = 64*(k-1)
    main,flat,worst = constants(r,k,54 if label=="both" else 27)
    total = plain = S
    constant = 0
    prefix = [stencil]*4
    last = stencil
    for i,(cap,units,jump) in enumerate(limits):
        rho = tri = 0
        if i:
            rho,tri,sharp = growth(r,cap)
            constant += int(sharp)
            total,plain = step(total,rho),step(plain,tri)
        flags = (passes(main,total,units),passes(main,plain,units),
                 passes(flat,total,units),passes(worst,total,units))
        if r==PRIMARY:
            record((*key,i,jump,cap,units,rho,tri,total,plain,*flags))
        for a,flag in enumerate(flags):
            if flag and prefix[a]==i-1:
                prefix[a] = i
        if flags[0]:
            last = max(last,i)
        assert not jump or not any(flags)
    target = 4*prefix[0]>=7*stencil and 5*prefix[0]>=3*first
    return (study,label,k,r,stencil,first,prior,jump,int(total is not None),
            int(plain is not None),constant,prefix[0],last,*prefix[1:],int(target))


def control():
    # A one-step update on a zero background, before applying spatial weights.
    r = F(2)
    chi,lam,p,eta,ok = operator(r)
    indices = range(-2,66)
    x = {i:F(2)**(-20-i) if 0<=i<64 else F(0) for i in indices}
    def inner(a,b):
        return H*sum(a[i]*b[i] for i in indices)
    def apply(op,u):
        return {i:(op.lam+2*op.chi/H**2)*u[i]-op.chi*(u.get(i-1,0)+u.get(i+1,0))/H**2
                for i in indices}
    before = {i:(1-11*D)*x[i] for i in indices}
    raw = {i:((2+D*D*(1-x[i]**2))*x[i]+(D/H)**2*(x.get(i-1,0)+x.get(i+1,0)-2*x[i])-
             (1-G*D/2)*before[i])/(1+G*D/2) for i in indices}
    b,u,v = [{i:t[i]*r**i for i in indices} for t in (before,x,raw)]
    old = {i:(u[i]-b[i])/D for i in indices}
    new = {i:(v[i]-u[i])/D for i in indices}
    z = {i:(new[i]+old[i])/2 for i in indices}
    Y = {i:(2*lam-x[i]**2)*u[i]-eta*(u.get(i+1,0)-u.get(i-1,0))/H for i in indices}
    for label,op in (("weighted",operator(r)),("omitted",operator(F(1)))):
        Au = apply(op,u)
        E = (inner(old,old)+inner(b,Au))/2
        E2 = (inner(new,new)+inner(v,Au))/2
        if label=="weighted":
            rho = growth(r,65536)[0]
            diff = D*(inner(z,Y)-G*inner(z,z))
            a = {i:new[i]-old[i]+D*Au[i] for i in indices}
            total = inner(z,z)+inner(a,a)/4+inner(u,Au)-D*D*inner(Au,Au)/4
            assert E2-E==diff and E2+E==total
        else:
            rho = sqrt_up(D*D*F(5,2)**2/op.p)
        passed = (E2-E)*S<=rho*(E2+E)
        assert passed==(label=="weighted")
        yield (label,r,op.chi,op.lam,op.p,int(op.ok),rho,E,E2,E2-E,E2+E,int(passed))
    bad = operator(F(8))
    assert not bad.ok
    yield ("excluded",8,bad.chi,bad.lam,bad.p,0,None,None,None,None,None,None)


def main():
    with ((HERE/"bounds.csv").open("w",newline="") as out,
          (HERE/"tests.csv").open("w",newline="") as result,
          (HERE/"controls.csv").open("w",newline="") as demo):
        def write(stream,header):
            table = csv.writer(stream,lineterminator="\n")
            columns = header.split()
            table.writerow(columns)
            def emit(row):
                assert len(row)==len(columns)
                table.writerow(row)
            return emit
        record = write(out,BOUNDS)
        test = write(result,TESTS)
        synthetic = write(demo,CONTROLS)
        for row in control():
            synthetic(row)
        for study in (119,121):
            for key,prior,limits in compare(study,*sources(study)):
                for r in RATIOS:
                    test(analysis(key,prior,limits,r,record))
                print("123",key,"weight checks complete",flush=True)


if __name__=="__main__":
    main()
