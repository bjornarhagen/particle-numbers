"""311. Route the Fourier overlaps of a sampled ring to two power ports."""
from cmath import exp
from collections import Counter
import csv
from fractions import Fraction as F
from math import sqrt, tau
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIMES = (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61)
FIB = [1,2]
while len(FIB) < 14:
    FIB.append(FIB[-1]+FIB[-2])


def powers():
    for N in (8,16,32,64):
        def mode(k):
            return [exp(1j*tau*k*j/N) for j in range(N)]
        waves = {k:mode(k) for k in range(1,N+1)}
        for label,mask in (("prime",PRIMES),("fibonacci",FIB)):
            chosen = [k for k in mask if k <= N]

            def read(field):
                coefficients = [sum(z*w.conjugate() for z,w in zip(field,waves[k]))/N
                                for k in chosen]
                total = sum(abs(z)**2 for z in field)/N
                return sum(abs(c)**2 for c in coefficients)/total, abs(sum(coefficients))

            alias = read(mode(3-N))[0]
            cancel,combined = read([x-y for x,y in zip(waves[2],waves[3])])
            yes = [sum(waves[k][j] for k in chosen) for j in range(N)]
            no = [-sum(row[j] for k,row in waves.items() if k not in chosen)
                  for j in range(N)]
            gap = max(abs(x-y) for x,y in zip(yes[1:],no[1:]))
            assert abs(yes[0]-no[0]) == N
            controls = alias,cancel,combined,gap,read(yes)[0],read(no)[0]

            for r2 in (F(0),F(1,4),F(3,8),F(1,2),F(9,16)):
                a,b = float(1-r2),sqrt(r2*(1-r2))
                u = [a*x+b*y for x,y in zip(waves[3],waves[4])]
                v = [b*x+a*y for x,y in zip(waves[3],waves[4])]
                p,q = read(u)[0],read(v)[0]
                robust = int(r2+F(1,8) < F(1,2))
                yield (label,N,len(chosen),r2,robust,
                       *(f"{x:.12f}" for x in (p,q,*controls)))


def costs():
    for m in range(4,15,2):
        selected = FIB[:m]
        N = selected[-1]
        w = {k:1-F(k,N+1) for k in selected}
        pairs,weights = Counter(),Counter()
        for j in selected:
            for k in selected:
                pairs[j+k] += 1
                weights[j+k] += w[j]*w[k]
        p2 = sum(v*v for v in w.values())
        p4 = sum(v*v for v in weights.values())
        yield N,m,p2,p4,p2**3/p4,max(pairs.values())


def save(file, header, rows):
    with (HERE/file).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("powers.csv","label N bins r2 robust selected rejected alias cancel_power "
         "coherent missing_gap missing_yes missing_no",powers())
    save("costs.csv","N m P2 P4 variation2_lower max_pairs",costs())
