"""318. Full populations and exact integration of noisy phase histograms."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
BLOCKS = (64,1024,4096,8192,32768)


def screening_cutoff(N):
    # Floor log2(N**10) only after multiplying the logarithm by ten.
    return isqrt((N**10).bit_length()-1)


def populations(N):
    limit = 2*N
    live = bytearray([1])*limit
    for p in range(2,isqrt(limit-1)+1):
        if live[p]:
            for k in range(p*p,limit,p):
                live[k] = 0
    cutoff = screening_cutoff(N)
    allowed = bytearray([1])*limit
    for p in range(2,cutoff+1):
        if live[p]:
            for k in range(p,limit,p):
                allowed[k] = 0
    prime = [k for k in range(N,limit) if live[k]]
    ordinary = [k for k in range(N,limit) if not live[k]]
    screened = [k for k in ordinary if allowed[k]]
    return cutoff,prime,ordinary,screened


def residue_tv(left, right, modulus):
    a = Counter(k%modulus for k in left)
    b = Counter(k%modulus for k in right)
    diff = sum(abs(a[k]*len(right)-b[k]*len(left)) for k in a.keys() | b.keys())
    return F(diff,2*len(left)*len(right))


def accuracy(prime, composite):
    def fraction(group):
        return F(sum(gcd(k,210) == 1 for k in group),len(group))
    return (1+fraction(prime)-fraction(composite))/2


def area(samples, period):
    # Shift all uniform arcs by a common half-width. Each starts at its center.
    width = period//16
    assert 16*width == period
    jumps = Counter()
    start = 0
    for position,weight in samples:
        jumps[position] += weight
        end = position+width
        if end >= period:
            end -= period
            start += weight
        jumps[end] -= weight
    total,previous,height = 0,0,start
    for at in sorted(jumps):
        total += abs(height)*(at-previous)
        previous = at
        height += jumps[at]
    assert height == start
    return total+abs(height)*(period-previous)


def movie_tv(prime, composite, num, period, adaptive):
    groups = defaultdict(list)
    for group,weight in ((prime,len(composite)),(composite,-len(prime))):
        for n in group:
            residue = n%210 if adaptive else 0
            factor = 2 if adaptive and residue%3 != 1 else 1
            groups[residue].append((n*n*num*factor % period,weight))
    total = sum(area(samples,period) for samples in groups.values())
    return F(total,2*len(prime)*len(composite)*(period//16))


def decimal(x):
    return f"{float(x):.12f}"


def save(name,header,rows):
    with (HERE/name).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    # Post-study checks at an exact power of two and between powers.
    assert [screening_cutoff(n) for n in (1023,1024,1025,4389,4390,5000)] == [9,10,10,10,11,11]
    scale = 2**80
    root = isqrt(2*scale**2)
    assert root**2 < 2*scale**2 < (root+1)**2
    angles = (("rational",16,176),
              ("near",scale*2**56+11*root,11*scale*2**56),
              ("other",root,scale))
    distribution,controls = [],[]
    for N in BLOCKS:
        z,prime,ordinary,screened = populations(N)
        reports = (accuracy(prime,ordinary),accuracy(prime,screened),
                   residue_tv(prime,ordinary,210),residue_tv(prime,screened,210),
                   residue_tv(prime,screened,65536))
        distribution.append((N,z,len(prime),len(ordinary),len(screened),*map(decimal,reports)))
        for name,num,period in angles:
            distances = [movie_tv(prime,screened,num,period,a) for a in (False,True)]
            controls.append((N,name,*map(decimal,distances)))
    save("distributions.csv","N z primes ordinary screened accuracy screened_accuracy "
         "TV210 screened_TV210 screened_TV65536",distribution)
    save("controls.csv","N setting single_TV adaptive_TV",controls)


if __name__ == "__main__":
    run()
