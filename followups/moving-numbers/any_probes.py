"""Finite positive shift laws nulling a chosen set of calibrated harmonics."""
from itertools import combinations
import numpy as np


def cycle(indices):
    size=max(indices)
    state=(0,)*size
    seen={}
    bits=[]
    while state not in seen:
        seen[state]=len(bits)
        b=int(not any(state[-d] for d in indices))
        bits.append(b)
        state=state[1:]+(b,)
    return bits[seen[state]:]


def cancel(indices):
    mask=cycle(indices)
    p=len(mask)
    e=np.flatnonzero(mask)
    r=len(e)
    assert p<=(len(indices)+1)*r
    assert all(not mask[(x+d)%p] for x in e for d in indices)
    m=np.exp(2j*np.pi*np.outer(np.arange(p),e)/p)
    if r>1:
        coeff=np.linalg.svd(m[:r-1],full_matrices=True)[2][-1].conj()
    else:
        coeff=np.ones(1)
    w=abs(m[r-1:]@coeff)**2
    s=(2*np.arange(len(w))-(len(w)-1))/p
    return s,w/w.sum()


if __name__=="__main__":
    worst=0.
    count=0
    for k in range(1,7):
        for indices in combinations(range(1,13),k):
            s,w=cancel(indices)
            assert max(abs(s))<=k/(k+1)+1e-12
            loss=max(abs(np.exp(1j*np.pi*np.outer(indices,s))@w))
            worst=max(worst,loss)
            count+=1
    assert worst<1e-10
    print("index sets",count,"residual below 1e-10")
    for indices in ((1,2),(1,6),(2,4),(1,2,3)):
        s,w=cancel(indices)
        print(indices,"radius",round(s[-1],6),"masses",w.round(6))
