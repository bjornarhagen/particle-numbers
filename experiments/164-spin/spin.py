"""Exact rotation and term-count tables for study 164."""
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path


HERE = Path(__file__).resolve().parent


def save(name,header,data):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)


def poly(k,x):
    a,b = 1,2*x
    for _ in range(k):
        a,b = b,2*x*b-a
    return a


def rotations():
    # Angle t*pi. The scalar and spinor eigenphases are powers of i.
    for t in range(5):
        for m in range(-3,4):
            for w in (-2,0,F(1,2),2):
                tr = (-1)**((-m*t)%2)
                yield "scalar",m,w,"","",t,1,tr,1,F(1+tr,2)
        for k in range(9):
            tr = sum((1,0,-1,0)[(2*j-k)*t%4] for j in range(k+1))
            assert tr==poly(k,(1,0,-1,0)[t%4])
            yield "spin","","",k,"",t,k+1,tr,1,F(k+1+tr,2*(k+1))
            for b in (0,F(1,4),F(1,2),1):
                ker = poly(k,1-b+b*(-1)**t)
                # Trace polynomial of 151. No physical spin transformation assumed.
                yield "kernel","","",k,b,t,k+1,ker,"",""


def weights(sums,k):
    counts = Counter(sums)
    terms = {}
    for L in range(max(p for p,q in counts)+1):
        for B in range(k%2,k+1,2):
            n = (counts[L,B]-counts[L+1,B]
                 -counts[L,B+2]+counts[L+1,B+2])
            assert n>=0
            if n:
                terms[B,L] = n
    return terms,counts.total()


def terms():
    orbitals = list(product((-1,0,1),(-1,1)))
    for rule,choose,occupancies in (
            ("antisymmetric",combinations,range(7)),
            ("symmetric",combinations_with_replacement,(2,)),
            ("ordered",lambda r,k:product(r,repeat=k),(2,))):
        for k in occupancies:
            sums = ((sum(m for m,q in z),sum(q for m,q in z))
                    for z in choose(orbitals,k))
            entries,total = weights(sums,k)
            subtotal = 0
            for (B,L),count in sorted(entries.items()):
                for J2 in range(abs(2*L-B),2*L+B+1,2):
                    assert J2%2==k%2
                    subtotal += count*(J2+1)
                    yield rule,k,str(B+1)+"SPD"[L],F(J2,2),count,J2+1,total
            assert subtotal==total


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("rotations","case m omega k b angle_pi dimension trace norm2 reference",rotations())
    levels = list(terms())
    save("terms","exchange k term J copies states_per_J total",levels)
