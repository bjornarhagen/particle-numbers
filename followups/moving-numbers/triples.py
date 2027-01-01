"""Three integer readings from a common five-point sampler, with exact arithmetic."""
from fractions import Fraction as Q
from itertools import product
from moments import area, at, lin, mul, phi, response, spatial


nodes = [Q(i,12) for i in (3,6,9,10,12)]


def inverse(matrix):
    n = len(matrix)
    rows = [list(row)+[Q(i==j) for j in range(n)] for i,row in enumerate(matrix)]
    for i in range(n):
        j = next(k for k in range(i,n) if rows[k][i])
        rows[i],rows[j] = rows[j],rows[i]
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for j in range(n):
            if i!=j:
                rows[j] = [x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    return [r[n:] for r in rows]


matrix = [[at(p,s) for p in spatial(phi)] for s in nodes]
weights = inverse(matrix)


def launch(word,n,side):
    a,b,c = word
    u = [-Q(side,2),side]
    P = lin([a-3*Q(c,14),b,6*c],[[1],mul([2],u),mul(u,u)])
    return mul(phi,P,[Q(1,4*n)])


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def reader(e,n):
    # Three fixed rows, applied directly to the same five point measurements.
    m = Q(2,15*n)
    x = lin([16/(m*m*e**2)],[weights[0]])
    y = lin([-1536/(m*m*e**4)],[weights[4]])
    z = lin([512/(m*m*e**4)],[weights[3]])
    return x,lin([14,-28],[y,x]),lin([196,-392,385],[z,y,x])


def target(left,right):
    return tuple(sum(left[i]*right[k-i] for i in range(k+1)) for k in range(3))


if __name__ == "__main__":
    for i,row in enumerate(weights):
        assert [dot(row,v) for v in zip(*matrix)] == [int(j==i) for j in range(5)]
    print("five inverse row norms",*(f"{float(sum(map(abs,row))):.4g}" for row in weights))
    n = 1
    e = Q(1,100)
    rows = reader(e,n)
    largest = [0,0,0]
    cases = set()
    for a,b in product(product((-1,0,1),repeat=3),repeat=2):
        g,h = launch(a,n,-1),launch(b,n,1)
        c,d = response(g,h)
        # Keep every term through order four, including the coincident leading mode.
        signals = [e**2*c*r[0]+e**4*dot(d,r) for r in matrix]
        output = [dot(row,signals) for row in rows]
        wanted = target(a,b)
        assert tuple(map(round,output))==wanted
        largest = [max(x,abs(y-z)) for x,y,z in zip(largest,output,wanted)]
        cases.add((a,b))
    print("fourth-order launch pairs and max errors",len(cases),*(f"{float(x):.5g}" for x in largest))
    print("absolute gains at inverse coupling 100",*(f"{float(sum(map(abs,row))):.5g}" for row in rows))
