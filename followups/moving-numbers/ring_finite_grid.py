"""A common annihilator for all tables and retention probabilities."""
from itertools import product
from collections import Counter


def size(n,m):
    return 1+sum((k//2+1)*n**(k-1) for k in range(2,m+1))


def killed(n,k,j):
    # Relative coordinates, last j signs negative. All hop and contact rates one.
    signs = (1,)*(k-j)+(-1,)*j
    labels = tuple(product(range(n),repeat=k-1))
    idx = {z:i for i,z in enumerate(labels)}
    rows = []
    for i,loc in enumerate(labels):
        a = (0,)+loc
        kill = sum(x==y for l,x in enumerate(a) for y in a[:l])
        row = Counter({i:-k-kill})
        for l,d in enumerate(signs):
            b = a[:l]+((a[l]+d)%n,)+a[l+1:]
            row[idx[tuple((x-b[0])%n for x in b[1:])]] += 1
        rows.append(row)
    return rows


def poly(rows):
    # Characteristic polynomial in descending order, by Newton identities.
    n = len(rows)
    c = [1]
    a = [[int(i==j) for j in range(n)] for i in range(n)]
    tr = [0]
    for k in range(1,n+1):
        a = [[sum(v*a[i][j] for i,v in row.items()) for j in range(n)] for row in rows]
        tr.append(sum(a[i][i] for i in range(n)))
        s = -sum(x*tr[k-j] for j,x in enumerate(c))
        assert s%k==0
        c.append(s//k)
    return c


def common(n,m):
    out = [1,0]
    for k in range(2,m+1):
        for j in range(k//2+1):
            p = poly(killed(n,k,j))
            nxt = [0]*(len(out)+len(p)-1)
            for a,x in enumerate(out):
                for b,y in enumerate(p):
                    nxt[a+b] += x*y
            out = nxt
    return out


if __name__ == "__main__":
    assert len(common(4,3))==1+size(4,3)
    for n,m in ((4,3),(4,4),(4,5),(5,5)):
        print(n,m,"grid size",size(n,m))
