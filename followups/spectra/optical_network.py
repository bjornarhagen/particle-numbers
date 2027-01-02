"""Exact feasibility on small simple graphs. Enumerate cycles only on toy inputs."""
from itertools import combinations, permutations
from fractions import Fraction as F
from optical_rectangle import square


def cycles(y):
    nodes = sorted({k for e in y for k in e})
    assert all(i!=j and (j,i) not in y and w>0 for (i,j),w in y.items())
    for n in range(3,len(nodes)+1):
        for a in combinations(nodes,n):
            for rest in permutations(a[1:]):
                if rest[0]>rest[-1]:
                    continue
                walk = (a[0],)+rest+(a[0],)
                v = []
                for i,j in zip(walk,walk[1:]):
                    if (i,j) in y:
                        v.append((1,F(y[i,j])))
                    elif (j,i) in y:
                        v.append((-1,F(y[j,i])))
                    else:
                        break
                else:
                    yield sum(s*x for s,x in v),sum(s for s,x in v),sum(x for s,x in v)


def tolerance(y):
    m = F(0)
    offsets = []
    for x,k,r in cycles(y):
        if k:
            offsets.append((x/k,r/abs(k)))
        else:
            m = max(m,abs(x)/r)
    for (x,r),(z,t) in combinations(offsets,2):
        m = max(m,abs(x-z)/(r+t))
    return m


def offset(y,eta):
    if eta<tolerance(y):
        return None
    return max((x/k-eta*r/abs(k) for x,k,r in cycles(y) if k),default=F(0))


if __name__=="__main__":
    y = square(F(1,64))
    assert tolerance(y)==F(1,217)
    assert offset(y,F(1,400)) is None
    exact = square()
    altered = {e:v+F(e[0]-e[1],50)+F(1,20) for e,v in exact.items()}
    assert tolerance(altered)==0 and offset(altered,0)==F(1,20)
    tree = {(k,2):F(k*k) for k in (3,4,8)}
    assert tolerance(tree)==0
    print("perturbed rectangle, invisible shifts and cycle-free control verified")
