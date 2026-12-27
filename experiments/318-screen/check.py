"""318. Reconstruct class labels and count centers in circular windows."""
import argparse
from bisect import bisect_left
from collections import defaultdict
import csv
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOL = F(1,10**10)
BLOCKS = {64:7,1024:10,4096:10,8192:11,32768:12}


def populations(N,cutoff):
    composite = {x*y for x in range(2,isqrt(2*N)+1)
                 for y in range(max(x,(N+x-1)//x),(2*N-1)//x+1)}
    prime = set(range(N,2*N))-composite
    screened = {n for n in composite if all(n%k for k in range(2,cutoff+1))}
    return prime,composite,screened


def residues(left,right):
    p,q = [0]*210,[0]*210
    for n in left:
        p[n%210] += 1
    for n in right:
        q[n%210] += 1
    # Sum only the positive part of the signed measure.
    tv = sum(max(0,F(a,len(left))-F(b,len(right))) for a,b in zip(p,q))
    errors = sum(q[j] for j in range(210) if gcd(j,210) == 1)
    assert all(p[j] == 0 for j in range(210) if gcd(j,210) > 1)
    return 1-F(errors,2*len(right)),tv


def movie(prime,screened,beta,adaptive):
    size = 32*beta.denominator
    radius = size//32
    grouped = defaultdict(lambda: ([],[]))
    for i,population in enumerate((prime,screened)):
        for n in population:
            j = n%210 if adaptive else -1
            k = 2 if j >= 0 and n%3 in (0,2) else 1
            point = (n*n*k*32*beta.numerator) % size
            grouped[j][i].append(point)

    def copies(values):
        return sorted(2*(v+w) for v in values for w in (-size,0,size))

    def count(centers,mid):
        return (bisect_left(centers,mid+2*radius)
                -bisect_left(centers,mid-2*radius))

    area = 0
    for left,right in grouped.values():
        p,q = copies(left),copies(right)
        edges = {(x+delta)%size for x in left+right for delta in (-radius,radius)}
        edges.update((0,size))
        edges = sorted(edges)
        for a,b in zip(edges,edges[1:]):
            diff = count(p,a+b)*len(screened)-count(q,a+b)*len(prime)
            area += max(0,diff)*(b-a)
    return F(area,2*radius*len(prime)*len(screened))


def load(name,header):
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        return list(reader)


def verify(values,reports):
    assert len(values) == len(reports)
    assert all(abs(F(a)-b) < TOL for a,b in zip(values,reports))


def check(details):
    tests,unclear = {},[]
    rows = load("distributions.csv","N z primes ordinary screened accuracy screened_accuracy "
                "TV210 screened_TV210 screened_TV65536")
    table = load("controls.csv","N setting single_TV adaptive_TV")
    assert len(rows) == 5 and len(table) == 15
    controls = {(int(n),name):values for n,name,*values in table}
    assert len(controls) == 15
    root = F(isqrt(2**193)+1,2**96)
    assert (root-F(1,2**96))**2 < 2 < root**2
    assert 64*65536**2*root/2**56 < F(1,10**5)
    assert F(64*65536**2,2**80) < F(1,10**12)
    angles = {"other":root,"near":F(1,11)+root/2**56,"rational":F(1,11)}
    todo = set(BLOCKS)
    for size,cutoff,np,nc,ns,*values in rows:
        N,z = int(size),int(cutoff)
        todo.remove(N)
        assert z == BLOCKS[N] and 2**(z*z) <= N**10 < 2**((z+1)**2)
        prime,ordinary,screened = populations(N,z)
        assert list(map(len,(prime,ordinary,screened))) == list(map(int,(np,nc,ns)))
        score,plain_tv = residues(prime,ordinary)
        screened_score,first = residues(prime,screened)
        assert not ({n%65536 for n in prime} & {n%65536 for n in screened})
        verify(values,(score,screened_score,plain_tv,first,1))
        assert screened_score == F(1,2)
        tests["ordinary",N] = score > F(9,10)
        if N == 64:
            tests["tiny"] = score > F(98,100) and screened == {121}
        if N == 32768:
            tests["first"] = first < F(12,100)
        if details:
            print("N",N,"screen",z,"counts",np,nc,ns,*values)
        distances = {}
        for name,beta in angles.items():
            single,pair = (movie(prime,screened,beta,adaptive) for adaptive in (False,True))
            saved = controls.pop((N,name))
            verify(saved,(single,pair))
            assert 0 <= single <= 1 and first <= pair <= 1
            distances[name] = single,pair
            if details:
                print(name,*saved)
        for a,b in zip(distances["near"],distances["rational"]):
            assert abs(a-b) < F(1,10**5)
        if N == 4096:
            tests["rational",N] = distances["rational"][0] > F(1,10)
        if N == 8192:
            tests["rational",N] = distances["rational"][0] < F(1,10)
        if N == 32768:
            single,pair = distances["other"]
            if min(abs(single-F(1,10)),abs(pair-F(1,10))) <= TOL:
                unclear.append("other")
            else:
                tests["other"] = single < F(1,10) < pair
    assert not todo and not controls
    print("318 checked five population blocks and 15 movie pairs. Unresolved",unclear)
    print("Failed predictions",[label for label,yes in tests.items() if not yes])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    check(parser.parse_args().details)
