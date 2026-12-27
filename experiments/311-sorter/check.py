"""311. Read the two-position kernel and count frequency differences."""
import argparse
import csv
from fractions import Fraction as F
from math import cos, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOL = 1e-9
MASKS = {"prime":(2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61),
         "fibonacci":(1,2,3,5,8,13,21,34,55,89,144,233,377,610)}


def load(name, header):
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        return list(reader)


def powers(details):
    rows = load("powers.csv","label N bins r2 robust selected rejected alias cancel_power "
                "coherent missing_gap missing_yes missing_no")
    todo = {(mask,n,r) for mask in MASKS for n in (8,16,32,64)
            for r in (0,F(1,4),F(3,8),F(1,2),F(9,16))}
    for name,size,count,error,good,*values in rows:
        N,r = int(size),F(error)
        todo.remove((name,N,r))
        selected = {k for k in MASKS[name] if k <= N}
        assert len(selected) == int(count)
        roots = [complex(cos(2*pi*j/N),sin(2*pi*j/N)) for j in range(N)]

        def wave(k,j):
            return roots[k*j % N]
        kernel = [sum(wave(k,-j) for k in selected) for j in range(N)]

        def read(field):
            power = sum(x*y.conjugate()*kernel[(j-k)%N]
                        for j,x in enumerate(field) for k,y in enumerate(field))
            assert abs(power.imag) < TOL*N*N
            return power.real/(N*sum(abs(z)**2 for z in field))

        def mix(a,b):
            return [float(1-r)*wave(a,j)+sqrt(r-r*r)*wave(b,j) for j in range(N)]
        u,v = mix(3,4),mix(4,3)
        alias = [wave(3-N,j) for j in range(N)]
        cancel = [wave(2,j)-wave(3,j) for j in range(N)]
        combined = abs(sum(x*k for x,k in zip(cancel,kernel))/N)
        pos = [w.conjugate() for w in kernel]
        neg = [w-N if j == 0 else w for j,w in enumerate(pos)]
        gap = max(abs(x-y) for x,y in zip(pos[1:],neg[1:]))
        assert abs(pos[0]-neg[0]) == N
        measured = (read(u),read(v),read(alias),read(cancel),combined,gap,read(pos),read(neg))
        expected = (1-r,r,1,1,0,0,1,0)
        assert len(values) == len(expected)
        for raw,actual,ideal in zip(values,measured,expected):
            assert abs(float(raw)-actual) < TOL and abs(actual-ideal) < TOL
        assert int(good) == (1-r-F(1,8) > F(1,2) >= r+F(1,8)) == (r < F(3,8))
        if r == F(1,2):
            assert u == v
        if details:
            print(name,N,r,*measured)
    assert not todo


def costs(details):
    rows = load("costs.csv","N m P2 P4 variation2_lower max_pairs")
    todo = {4,6,8,10,12,14}
    bounds = {}
    for size,count,a,b,c,maximum in rows:
        N,m = int(size),int(count)
        todo.remove(m)
        mask = set(MASKS["fibonacci"][:m])
        assert max(mask) == N
        diff = {}
        for j in mask:
            for k in mask:
                diff[j-k] = diff.get(j-k,0)+(N+1-j)*(N+1-k)
        p2 = F(diff[0],(N+1)**2)
        p4 = F(sum(t*t for t in diff.values()),(N+1)**4)
        lower = p2**3/p4
        peak = max(sum(s-k in mask for k in mask) for s in range(2,2*N+1))
        assert (p2,p4,lower,peak) == (F(a),F(b),F(c),int(maximum))
        assert p2 >= F(m-2,4) and p4 <= 4*m*m and lower <= m and peak <= 4
        bounds[m] = lower
        if details:
            print("selected",m,"through",N,"squared lower bound",float(lower))
    assert not todo
    tests = {m:bounds[m] > bounds[m-2] for m in bounds if m > 4}
    tests["last"] = bounds[14] > 3
    return [case for case,result in tests.items() if not result]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    details = parser.parse_args().details
    powers(details)
    print("311 verified 40 power pairs and six cost bounds. Failed predictions",costs(details))
