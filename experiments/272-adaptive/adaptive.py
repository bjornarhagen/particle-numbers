"""272. Exact spin minors and candidate tests in monomial coordinates."""
import csv
from collections import defaultdict
from itertools import combinations
from math import comb, factorial, gcd
from pathlib import Path


def subsets(n,k):
    return combinations(range(n),k)


def mask(indices):
    return sum(1<<i for i in indices)


def spin(m):
    matrix = [[[0]*(m+1) for _ in range(m+1)] for _ in range(m+1)]
    for j in range(m+1):
        for k in range(m-j+1):
            for l in range(j+1):
                matrix[k+l][j][k+j-l] += comb(m-j,k)*comb(j,l)*(-1)**(j-l)
    return matrix


def evaluate(P,u,d=1):
    # Return d^degree P(u/d) including the full nominal degree.
    return [[sum(v*u**i*d**(len(p)-1-i) for i,v in enumerate(p)) for p in row] for row in P]


def weighted(m,P):
    n = m+1
    for u in range(2*m+1):
        A = evaluate(P,u)
        w = [factorial(j)*factorial(m-j) for j in range(n)]
        for j in range(n):
            for k in range(j,n):
                value = sum(w[r]*A[r][j]*A[r][k] for r in range(n))
                assert value == (1+u*u)**m*w[j]*(j==k)


def minors(m,P):
    prev = {((),()):[1]}
    n = m+1
    for k in range(1,n+1):
        curr = {}
        for I in subsets(n,k):
            for J in subsets(n,k):
                poly = [0]*(m*k+1)
                for w,j in enumerate(J):
                    small = prev[I[1:],J[:w]+J[w+1:]]
                    for a,x in enumerate(P[I[0]][j]):
                        if x:
                            dx = (-1)**w*x
                            for b,y in enumerate(small):
                                poly[a+b] += dx*y
                curr[I,J] = poly
                order = sum(abs(i-j) for i,j in zip(I,J))
                down = sum(max(j-i,0) for i,j in zip(I,J))
                assert not any(poly[:order]) and poly[order]*(-1)**down > 0
                norm = sum(map(abs,poly))
                assert norm <= factorial(k)*2**(m*k)
                half = sum(v<<(m*k-i) for i,v in enumerate(poly))
                yield m,k,mask(I),mask(J),order,poly[order],norm,sum(poly),half
        prev = curr


def full_rank(rows):
    # Integer row operations. Return rank after eliminating every column.
    rank = 0
    for j in range(len(rows[0])):
        pivot = next((i for i in range(rank,len(rows)) if rows[i][j]),None)
        if pivot is None:
            continue
        rows[rank],rows[pivot] = rows[pivot],rows[rank]
        top = rows[rank]
        for i in range(rank+1,len(rows)):
            row = rows[i]
            if not row[j]:
                continue
            delta = [top[j]*a-row[j]*b for a,b in zip(row,top)]
            d = gcd(*delta)
            rows[i] = [v//d for v in delta] if d else delta
        rank += 1
    return rank


def products(m,P):
    n = m+1
    d = factorial(n)*2**(m*n)+1
    A = [[int(i==j) for j in range(n)] for i in range(n)]+evaluate(P,1,d)[:-1]
    vectors = []
    for which in subsets(2*n-1,n):
        coeffs = {(0,)*n:1}
        for k in which:
            out = defaultdict(int)
            for term,v in coeffs.items():
                for j,a in enumerate(A[k]):
                    out[term[:j]+(term[j]+1,)+term[j+1:]] += a*v
            coeffs = out
        assert len(coeffs)==comb(2*n-1,n)
        vectors.append([v for _,v in sorted(coeffs.items())])
    return full_rank(vectors)


def coherent(m,u):
    powers = [(1,0)]
    for _ in range(m):
        x,y = powers[-1]
        powers.append((u*x-u**(m+1)*y,u*y+u**(m+1)*x))
    vector = []
    for j,(x,y) in enumerate(powers):
        vector.append(x*x+y*y)
        for a,b in powers[:j]:
            vector.extend([x*a+y*b,y*a-x*b])
    return powers,vector


def binary(m,P,j):
    # Both monomial states (1, ±i in slot j) have equal normalization.
    n = m+1
    d = factorial(n)*2**(m*n)+1
    for row in evaluate(P,1,d):
        assert row[0] and row[j]
        assert len({row[0]**2+(s*row[j])**2 for s in (-1,1)})==1
    for u in (1,2):
        a,b = coherent(m,u)[0][j]
        if (1-b)**2+a*a != (1+b)**2+a*a:
            return u
    return 0


def continuum(m,P):
    # A column and the inverse image of slot 1 have disjoint supports.
    A = evaluate(P,1)
    w = [row[1] for row in evaluate(P,-1)]
    assert w[m//2]==0
    assert A[1][m//2]==0
    assert [sum(x*y for x,y in zip(row,w)) for row in A]==[
        2**m*(i==1) for i in range(m+1)]


def four(P):
    # Scale all coefficients by three. Pairs of entries give the
    # rational and sqrt(2) parts of the real and imaginary components.
    rays = []
    for s in (1,-1):
        rays.append([(3,0,0,0),(0,0,0,2*s),(-3,0,0,0)])
        rays.append([(3,0,0,0),(2,0,-2*s,0),(0,0,3*s,0)])

    def power(ray,form):
        a=b=c=d=0
        for (x,y),(r,s,u,v) in zip(form,ray):
            a += x*r-y*u
            b += x*s-y*v
            c += x*u+y*r
            d += x*v+y*s
        return a*a+c*c+2*(b*b+d*d),2*(a*b+c*d)

    for t,d in [(0,1),(1,2)]:
        states = set()
        for ray in rays:
            values = [power(ray,[(x,0) for x in row]) for row in evaluate(P,t,d)]
            assert [b for _,b in values] == [0]*3
            a,b,c = [x for x,_ in values]
            assert 2*a+b+2*c==44*(d*d+t*t)**2
            states.add(tuple(values))
        assert len(states)==1
    first = [power(ray,[(1,0),(0,1),(-1,0)]) for ray in rays]
    assert first[1]==first[3]
    return len({power(ray,[(1,0),(1,1),(0,2)]) for ray in rays})


def run():
    rows,tests = [],[]
    for m in range(1,7):
        def report(code,value,expected):
            tests.append((m,code,value,expected,int(value==expected)))

        n = m+1
        P = spin(m)
        weighted(m,P)
        data = list(minors(m,P))
        rows.extend(data)
        report("valid",len(data),comb(2*n,n)-1)
        report("half_zeros",sum(row[-1]==0 for row in data),0)
        if m%2==0:
            continuum(m,P)
            report("orthogonal_failure",int(any(row[-2]==0 for row in data)),1)
        print("m",m,"minors",len(data),"orthogonal zeros",sum(not row[-2] for row in data))
        if m<=3:
            report("products",products(m,P),comb(2*n-1,n))
        vectors = [coherent(m,u)[1] for u in range(1,2*m*(m+1)+2)]
        report("rank",full_rank(vectors),n*n)
        report("slot1",binary(m,P,1),1)
        if m>=4:
            report("slot4",binary(m,P,4),2)
        if m==2:
            report("four",four(P),4)
    for name,header,data in (
        ("minors","m size rows columns order lead norm at_one at_half",rows),
        ("controls","m test value expected passed",tests)):
        with Path(name+".csv").open("w",newline="") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(data)
    print("272 misses",[r[:3] for r in tests if not r[-1]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
