"""Bound the incoming characteristic integral using study 156's Fourier polynomials."""
import csv
from fractions import Fraction as F
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
TLO,THI = F("4.8707084490"),F("4.8707084492")
D,B,S = 2**48,2**40,2**80


def load(tag):
    source = "183-slips" if tag=="nodes" else "156-persist"
    path = HERE/(tag+".csv")
    if not path.is_file():
        path = HERE.parent/source/(tag+".csv")
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(name,header,data):
    with (HERE/(name+".csv")).open("w",newline="") as f:
        out = csv.writer(f,lineterminator="\n")
        out.writerow(header.split())
        out.writerows(data)


def constants():
    nodes = {z["test"]:z for z in load("nodes")}
    attempts = {z["input"]:z for z in load("attempts") if z["id"]=="2"}
    for key in ("32","exact"):
        r = attempts[key]
        assert [int(r[k]) for k in ("K","degree","rate","bits","step")]==[128,16,16,80,208]
        assert r["status"]=="permanent"
    assert all(r["passed"]=="1" for r in nodes.values())
    lo,hi = (F(nodes["slope"][k]) for k in ("lower","upper"))
    def partial(x):
        return sum(x**j/factorial(j) for j in range(21))
    x = THI/4
    lower = partial(TLO/4)
    upper = partial(x)+x**21/(factorial(21)*(1-x/22))
    yield "s",lo,hi
    yield "real_time",F(nodes["velocity"]["lower"]),F(nodes["velocity"]["upper"])
    yield "d",1/upper,1/lower
    yield "cap",lo*lower,hi*upper
    yield "coarse",F(120,297),F(121,295)
    yield "series",F(5,4)**17/factorial(17)+F(2,D),F(1,B)
    yield "power",F(1,B)+F(2,D)+127*F(2,B**2),F(2,B)
    yield "final",F(128*2,B),F(1,2**32)


def harmonics(theta):
    assert 0<=theta<=F(5,4)
    parts = [F(0),F(0)]
    for k in range(17):
        parts[k%2] += (-1)**(k//2)*theta**k/factorial(k)
    a,b = (v*D//1 for v in parts)
    l,r = D,0
    out = [(l,r)]
    for _ in range(128):
        l,r = (l*a-r*b)//D,(r*a+l*b)//D
        out.append((l,r))
    return out


def evaluate(rows,j,m,theta):
    # Horner in the local time, keeping a common denominator.
    coeff = rows[-1].copy()
    den = 1
    for row in rows[-2::-1]:
        den *= 2*m
        coeff = [u*den+(2*j+1)*v for u,v in zip(row,coeff,strict=True)]
    real,imag = 0,0
    roots = harmonics(theta)
    for l,c in enumerate(coeff,-128):
        a,b = roots[abs(l)]
        real += a*c
        imag += (-b if l<0 else b)*c
    return real*B//(S*D*den),imag*B//(S*D*den)


def boxes(m,steps):
    for i,step in enumerate(steps[:77]):
        assert i+1==int(step["step"])
        flat = [int(s) for s in step["coefficients"].split()]
        assert len(flat)==17*257
        rows = [flat[j:j+257] for j in range(0,len(flat),257)]
        c = F(sum(map(abs,flat)),S)
        t = F(sum(j*sum(map(abs,z)) for j,z in enumerate(rows)),S)
        a = F(sum(abs(z*(j%257-128)) for j,z in enumerate(flat)),S)
        err = (F("1.3e-13")+F(1,B)+c/2**32+t/(2*m)
               +a*(F(1,128*m)+F("5e-11")))
        for j in range(m):
            time = (i+F(2*j+1,2*m))/16
            real,imag = evaluate(rows,j,m,(TLO-time)/4)
            yield m,i+1,j,time,real,imag,err


def controls(m,ray):
    x = y = F(0)
    for _,step,j,t,a,b,err in ray:
        x += max(F(0),F(abs(a),B)-err)**2/(16*m)
        y += max(F(0),F(abs(b),B)-err)**2/(16*m)
        if j==m-1 and step in (16,32,48,64,77):
            for scale in (1,3):
                upper = F(17,16)*THI-x-scale*y
                yield m,step,scale,x,y,upper,int(upper<0)


def run():
    csv.field_size_limit(2**20)
    caps = list(constants())
    steps = [r for r in load("steps") if r["id"]=="2"]
    assert len(steps)==208
    all_rows,tests = [],[]
    for m in (1,8):
        block = list(boxes(m,steps))
        all_rows.extend(block)
        tests.extend(controls(m,block))
    save("constants","item lower upper",caps)
    save("ray","slabs step index center real40 imag40 error",all_rows)
    save("controls","slabs steps weight real_bound imag_bound upper negative",tests)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
