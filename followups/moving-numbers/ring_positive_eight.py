"""Reconstruct an eight-name product by exact change of basis."""
from fractions import Fraction as F
from itertools import product
from ring_observable_ideal import span, dot


def solve(matrix, target):
    n = range(len(target))
    rows = [list(map(F,row)) + [F(t)] for row,t in zip(matrix,target)]
    for i in n:
        j = next(k for k in n[i:] if rows[k][i])
        rows[i], rows[j] = rows[j], rows[i]
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for k in n:
            if k!=i:
                rows[k] = [x-rows[k][i]*y for x,y in zip(rows[k],rows[i])]
    return tuple(row[-1] for row in rows)


def decode(t,N=1000):
    m,l,p,q,u,a,h,v = map(F,t)
    x = 3*(m-l)/(N-1)+(F(15*N,8)-3)*l+N*p/8+(3-2*N)*q
    e = 10*(m-l)/N**2-10*(N-1)*(l-q)/N**2+q
    y = N*(p-e)+7*x+(m-e-x)/2
    z = m-e-x-y
    c = u+N*(7*l+p-8*q)/16
    return (e,(x+2*c-2*a)/4,(x+2*c+2*a)/4,(x-2*c-2*h)/4,(x-2*c+2*h)/4,
            (y-v)/2,(y+v)/2,z)


def basis(N=1000):
    units = [tuple(int(i==j) for i in range(8)) for j in range(8)]
    matrix = list(zip(*(decode(t,N) for t in units)))
    return [solve(matrix,t) for t in units]


def mul(s,t,w,N=1000,sign=1):
    m,l,p,q,u,a,h,v = s
    M,L,P,Q,U,A,H,V = t
    return (m*M,l*L,p*P+64*a*A/N**2,q*Q-sign*2*h*H/(N*(N-3)),l*U+u*L+w*v*V,
            p*A+a*P,q*H+h*Q,l*V+v*L)


def table8(w,N=1000,sign=1):
    B = basis(N)
    return [[decode(mul(i,j,w,N,sign),N) for j in B] for i in B]


if __name__=="__main__":
    I = range(8)
    for i,x in enumerate(basis()):
        assert decode(x)==tuple(int(i==j) for j in I)
    H = (0,1,1,-1,-1,0,0,0)
    for w in (0,F(1,1000)):
        T = table8(w)
        assert all(T[0][i][k]==(i==k) for i,k in product(I,repeat=2))
        assert all(T[i][j]==T[j][i] and sum(T[i][j])==1 for i,j in product(I,repeat=2))
        floor = min(min(T[i][j]) for i,j in product(I[1:],repeat=2))
        assert floor==F(158801,19940000000)
        for i,j,k,t in product(I,repeat=4):
            assert sum(T[i][j][a]*T[a][k][t] for a in I)==sum(
                       T[j][k][a]*T[i][a][t] for a in I)
        _,visible,ranks = span(T)
        assert len(visible)==7 and all(dot(row,H)==0 for row in visible)
        print("w, floor, T56(1), ranks, visible",w,floor,T[5][6][1],ranks,len(visible))
