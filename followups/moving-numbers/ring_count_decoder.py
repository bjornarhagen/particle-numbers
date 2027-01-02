"""Recover readings using only measured two- and three-input product rows."""
from fractions import Fraction as F
from itertools import product
import numpy as np
from ring_eight_readings import basis
from ring_positive_eight import solve
from ring_count_measure import row, dot
from ring_five_needed import tables
from ring_count_components import tensor
from ring_unique_count import fractional


def supports(B):
    groups = {}
    for a,block in enumerate(B):
        S = tuple(i for i,v in enumerate(block) if any(v))
        if a in S:
            groups.setdefault(S,[]).append(a)
    return groups


def recover(B,fifth):
    """B[a][i][j] reads q_a(ij). The callback reads q_a(ijM) for M uniform on C."""
    n = len(B)
    for S,C in supports(B).items():
        if len(S)==n:
            yield S,0,[1.]*n
            continue
        a = C[0]
        W = [[vector[j] for j in C] for vector in B[a]]
        I = basis(W)
        J = [C[j] for j in basis(zip(*(W[i] for i in I)))]
        r = len(I)
        assert len(J)==r and r>0
        WJ = [[raw[j] for j in J] for raw in B[a]]
        A = [WJ[i] for i in I]
        assert I[0]==0
        lift = [solve(list(zip(*A)),u) for u in WJ]
        if r==1:
            y = [1.]
        else:
            # Both indices of the symmetric triple-product matrix lift from I.
            minor = [[F(0)]*r for _ in I]
            for k,i in enumerate(I):
                minor[0][k] = minor[k][0] = sum(W[i])/len(C)
                for l in range(1,k+1):
                    minor[k][l] = minor[l][k] = fifth(a,i,I[l],C)
            H = [[dot(h,lift[j]) for j in J] for h in minor]
            P = np.array([solve(list(zip(*A)),h) for h in H],dtype=float)
            vals,vecs = np.linalg.eig(P)
            k = int(np.argmax(abs(vals)))
            assert abs(vals[k].imag)<1e-10 and vals[k].real>0
            y = vecs[:,k].real
        # WJ A^-1 y restores the entire B(.,v) column.
        values = np.asarray(lift,dtype=float)@y
        assert abs(values[0])>1e-12
        yield S,r,(values/values[0]).tolist()


def observer(T):
    I = range(len(T))
    B = [[[dot(row(T,a),T[i][j]) for j in I] for i in I] for a in I]
    calls = set()
    def fifth(a,i,j,C):
        calls.add((a,i,j))
        return sum(dot(B[a][k],T[i][j]) for k in C)/len(C)
    return B,fifth,calls


if __name__=="__main__":
    A = fractional(F(1,4))
    B = fractional(F(4,9))
    for T in (tables(1),tables(8),A,tensor(A,B)):
        data,fifth,used = observer(T)
        results = list(recover(data,fifth))
        for S,r,v in results:
            assert S==tuple(i for i,w in enumerate(v) if w>1e-8)
            assert min(v)>-1e-9
            assert max(abs(dot(v,T[i][j])-v[i]*v[j])
                       for i,j in product(range(len(T)),repeat=2))<1e-9
            print(len(T),r," ".join("%.8f"%abs(x) for x in v[:3]))
        assert len(used)<=(len(T)-1)*(len(T)-2)//2
        print("settings with five particles",len(used))
