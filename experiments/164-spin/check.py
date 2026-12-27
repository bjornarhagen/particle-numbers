"""Check study 164 using a closed polynomial and generating functions."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent


def rows(name,header):
    with (HERE/(name+".csv")).open() as stream:
        r = csv.reader(stream)
        assert next(r)==header.split()
        return list(r)


def rotations():
    r = rows("rotations","case m omega k b angle_pi dimension trace norm2 reference")
    expected = set()
    for t in range(5):
        for m in range(-3,4):
            for q in ("-2","0","1/2","2"):
                a = 1-2*(m*t%2)
                expected.add(("scalar",m,q,"","",t,1,a,1,int(a==1)))
        for k in range(9):
            # At odd multiples of pi the eigenvalues cancel in pairs
            # if k is odd. For even k the alternating sum is (-1)^(k/2).
            if t%2:
                a = 0 if k%2 else (-1)**(k//2)
            else:
                a = (-1)**(k*(t//2))*(k+1)
            expected.add(("spin","","",k,"",t,k+1,a,1,F(k+1+a,2*k+2)))
            for b in (0,F(1,4),F(1,2),1):
                x = 1-2*b*(t%2)
                trace = sum((-1)**j*comb(k-j,j)*(2*x)**(k-2*j) for j in range(k//2+1))
                expected.add(("kernel","","",k,b,t,k+1,trace,"",""))
    assert len(r)==len(expected)==365
    assert {tuple(z) for z in r}=={tuple(map(str,z)) for z in expected}


def multiply(poly,m,q,weights):
    result = Counter()
    for (j,a,b),n in poly.items():
        for h in weights:
            result[j+h,a+h*m,b+h*q] += n
    return result


def microstates():
    # Multiply a 1+z*x^m*y^q factor for each pair of projections.
    # In the symmetric model keep terms up to z^2 in its geometric series.
    a = b = Counter({(0,0,0):1})
    for u in range(-1,2):
        for v in (-1,1):
            a = multiply(a,u,v,(0,1))
            b = multiply(b,u,v,(0,1,2))
    tables = {}
    for k in range(7):
        tables["antisymmetric",k] = Counter({(p,q):n for (j,p,q),n in a.items() if j==k})
    tables["symmetric",2] = Counter({(p,q):n for (j,p,q),n in b.items() if j==2})
    # The ordered product of two single-particle projection tables.
    tables["ordered",2] = Counter({(p,q):(3-abs(p))*(2-abs(q)//2)
                                  for p in range(-2,3) for q in (-2,0,2)})
    return tables


def terms():
    expected = microstates()
    actual,totals = defaultdict(dict),Counter()
    for rule,k,s,J,copies,states,total in rows(
            "terms","exchange k term J copies states_per_J total"):
        key = rule,int(k)
        assert int(total)==expected[key].total()
        assert int(copies)==1 and 2*F(J)+1==int(states)
        assert (int(states)-1)%2==int(k)%2
        totals[key] += int(states)
        group = actual[key].setdefault(s,set())
        assert F(J) not in group
        group.add(F(J))
    assert expected.keys()==actual.keys()
    allowed = ("1S","2P","1S 3P 1D","4S 2P 2D")
    for (rule,k),names in actual.items():
        if rule=="antisymmetric":
            forecast = set(allowed[min(k,6-k)].split())
            assert totals[rule,k]==comb(6,k)
        else:
            forecast = {"3S","3D","1P"}
            if rule=="ordered":
                forecast.update(allowed[2].split())
        assert set(names)==forecast
        table = Counter()
        for name,J in names.items():
            L,B = "SPD".index(name[1]),int(name[0])-1
            assert min(J)==abs(L-F(B,2)) and max(J)==L+F(B,2)
            assert len(J)==max(J)-min(J)+1
            table.update((p,q) for p in range(-L,L+1) for q in range(-B,B+1,2))
        assert table==expected[rule,k] and table.total()==totals[rule,k]
    return actual


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    rotations()
    terms()
    print("164  Verified rotations and exchange tables")
