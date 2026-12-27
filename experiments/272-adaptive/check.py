"""272. Check via the exterior rotation ODE and polynomial restrictions."""
import argparse
import csv
from math import comb, factorial
from itertools import combinations, permutations
from pathlib import Path


def tables(name,header):
    with (Path(__file__).parent/(name+".csv")).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader)==header.split()
        return list(reader)


def exterior(m,k):
    n = m+1
    nodes = list(combinations(range(n),k))
    indices = {v:i for i,v in enumerate(nodes)}
    graph = []
    for I in nodes:
        edges = []
        for a,r in enumerate(I):
            for j,v in ((r+1,-r-1),(r-1,n-r)):
                if 0<=j<n and j not in I:
                    edges.append((indices[I[:a]+(j,)+I[a+1:]],v))
        graph.append(edges)
    for J in nodes:
        older = [0]*len(nodes)
        previous = [int(i==J) for i in nodes]
        powers = [previous]
        for d in range(m*k+1):
            current = []
            for i,edges in enumerate(graph):
                value = (m*k-d+1)*older[i]+sum(previous[j]*v for j,v in edges)
                assert value%(d+1)==0
                current.append(value//(d+1))
            powers.append(current)
            older,previous = previous,current
        assert not any(previous)
        for I,p in zip(nodes,zip(*powers[:-1])):
            yield I,J,p


def monomials(m,poly):
    for a in range(m+1):
        for b in range(m+1):
            prod = [0]*(2*m+1)
            for j in range(m+1):
                u = comb(m,a)*comb(m,b)*factorial(j)*factorial(m-j)
                for r,x in enumerate(poly[j,a]):
                    for s,y in enumerate(poly[j,b]):
                        prod[r+s] += u*x*y
            assert prod==[(comb(m,a)*factorial(m)*comb(m,k//2)
                           if a==b and k%2==0 else 0) for k in range(2*m+1)]


def determinant(rows):
    value = 0
    for perm in permutations(range(len(rows))):
        term = 1
        for i,j in enumerate(perm):
            term *= rows[i][j]
            for k in perm[:i]:
                if k>j:
                    term = -term
        value += term
    return value


def evaluations(m,mat):
    n = m+1
    rows = [[int(i==j) for j in range(n)] for i in range(n)]+mat[:m]
    count = 0
    for subset in combinations(range(2*n-1),m):
        chosen = [rows[i] for i in subset]
        x = [(-1)**j*determinant([r[:j]+r[j+1:] for r in chosen]) for j in range(n)]
        zero = tuple(i for i,row in enumerate(rows) if not sum(a*b for a,b in zip(x,row)))
        # Of all n-subset products only the complementary product survives.
        assert zero==subset
        count += 1
    return count


def restrictions(m):
    # Coefficient columns of z^j conjugate(z)^k on the curve,
    # reduced modulo 17 with i mapped to 4. Full rank lifts to C.
    basis = {}
    for j in range(m+1):
        for k in range(m+1):
            data = [0]*(2*m*(m+1)+1)
            for r in range(j+1):
                for s in range(k+1):
                    coeff = comb(j,r)*comb(k,s)*4**r*(-4)**s
                    data[j+k+(r+s)*m] += coeff
            for d in range(len(data)):
                if data[d]%17:
                    if d not in basis:
                        basis[d] = [x*pow(data[d],-1,17)%17 for x in data]
                        break
                    data = [(x-data[d]*y)%17 for x,y in zip(data,basis[d])]
    # Evaluation on degree+1 distinct integers is injective in char 0.
    return len(basis)


def first_separation(m,j,M):
    assert all(row[0]*row[j] for row in M)
    # Equal real-axis readings follow from conjugation. For the menu
    # the difference is proportional to Im z^j.
    for u in [1,2]:
        v = u**(m+1)
        if (v if j==1 else 4*u*v*(u*u-v*v)):
            return u
    return 0


def four(poly):
    # For (1,w,q) encode 3*Re w, 3*Re q and 3*Re(conj(w)q).
    from fractions import Fraction as Q
    cases = [(0,-3,0),(2,0,-2)]
    for t in (Q(0),Q(1,2)):
        matches = set()
        for a,b,c in cases:
            values = []
            for i in range(3):
                r,s,u = [sum(x*t**k for k,x in enumerate(poly[i,j])) for j in range(3)]
                values.append((9*r*r+8*s*s+9*u*u+6*(r*s*a+r*u*b+s*u*c))/comb(2,i))
            assert sum(values)==22*(1+t*t)**2
            matches.add(tuple(values))
        assert len(matches)==1

    l = Q(2,3)
    at_i = [(1+s*l)**2+(l-s)**2 for s in (1,-1)]
    assert at_i[0]==at_i[1]
    # The second entry in each tuple is the coefficient of sqrt(2).
    numerators = [((2*l-1)**2,0),(9+4*l*l,0)]
    numerators += [(5+4*l*l,s*6*l) for s in (1,-1)]
    return len(set(numerators))


def run(details):
    cases = tables("minors","m size rows columns order lead norm at_one at_half")
    records = {tuple(map(int,r[:4])):tuple(map(int,r[4:])) for r in cases}
    tests = tables("controls","m test value expected passed")
    controls = {(int(m),test):(int(val),int(expected),int(ok))
                for m,test,val,expected,ok in tests}
    assert len(cases)==len(records) and len(tests)==len(controls)
    misses = []
    for m in range(1,7):
        n = m+1
        def score(name,value,target):
            assert controls.pop((m,name))==(value,target,int(value==target))
            if value!=target:
                misses.append((m,name,value))

        poly = {}
        total = orthogonal = half = 0
        for k in range(1,n+1):
            for I,J,coeff in exterior(m,k):
                if k==1:
                    poly[I[0],J[0]] = coeff
                order = next(i for i,x in enumerate(coeff) if x)
                norm = sum(map(abs,coeff))
                assert norm<=factorial(k)<<(m*k)
                assert order==sum(abs(i-j) for i,j in zip(I,J))
                assert coeff[order]*(-1)**((order+sum(J)-sum(I))//2)>0
                val = 0
                for x in coeff:
                    val = 2*val+x
                key = m,k,sum(2**j for j in I),sum(2**j for j in J)
                expected = order,coeff[order],norm,sum(coeff),val
                assert records.pop(key)==expected, key
                total += 1
                half += int(val==0)
                orthogonal += int(sum(coeff)==0)
        score("valid",total,comb(2*n,n)-1)
        score("half_zeros",half,0)
        monomials(m,poly)
        if not m%2:
            # Row 1 of B(1) determines the inverse column by the metric.
            r = [sum(poly[1,j])*comb(m,j) for j in range(n)]
            assert r[m//2]==0
            assert [sum(sum(poly[i,j])*r[j] for j in range(n))
                    for i in range(n)]==[m*2**m*(i==1) for i in range(n)]
            score("orthogonal_failure",int(orthogonal>0),1)
        d = 1+(factorial(n)<<(m*n))
        M = [[sum(x*d**(m-k) for k,x in enumerate(poly[i,j])) for j in range(n)]
             for i in range(n)]
        if m<=3:
            score("products",evaluations(m,M),comb(2*n-1,n))
        score("rank",restrictions(m),n*n)
        score("slot1",first_separation(m,1,M),1)
        if m>=4:
            score("slot4",first_separation(m,4,M),2)
        if m==2:
            score("four",four(poly),4)
        if details:
            print("m",m,"minors",total,"zeros at 1 and 1/2",orthogonal,half)
    assert not records and not controls
    print("272 verified",len(cases),"minors",len(tests),"tests, misses",misses)
    assert all(name=="half_zeros" for _,name,_ in misses)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details",action="store_true")
    run(cli.parse_args().details)
