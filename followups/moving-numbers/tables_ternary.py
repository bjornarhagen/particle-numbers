"""Independent ternary grid census and a cross-check by eigenvectors."""
import numpy as np
from itertools import combinations
from table_changes import same, swap


def independently():
    picked=[]
    for start in range(0,3**12,6561):
        digits=(np.arange(start,start+6561)[:,None]//(3**np.arange(12)))%3
        T=np.zeros((len(digits),3,3,3),dtype=np.int16)
        T[:,0]=np.eye(3,dtype=int)
        T[:,:,0]=np.eye(3,dtype=int)
        T[:,1:,1:]=digits.reshape(-1,2,2,3)
        U=T[T.any(axis=1).all(axis=(1,2)) & T.any(axis=2).all(axis=(1,2))]
        v=np.einsum("nabj,njcd->nabcd",U,U)
        w=np.einsum("nbcj,najd->nabcd",U,U)
        picked.extend(U[(v==w).all(axis=(1,2,3,4))])
    return np.array(picked)


if __name__=="__main__":
    T=independently()
    assert len(T)==104 and np.all(T==T.swapaxes(1,2))
    f=np.ones((len(T),3))
    for step in range(80):
        f=(T.sum(axis=1)@f[:,:,None])[:,:,0]
        f=f/f[:,:1]
    assert np.max(abs(T@f[:,None,:,None]-(f[:,:,None]*f[:,None,:])[:,:,:,None]))<1e-10
    z=[tuple(tuple(map(int,v)) for v in a[1:,1:].reshape(4,3)) for a in T]
    count=other=0
    for i,j in combinations(range(len(T)),2):
        delta=max(abs(f[i]-f[j]))
        agree=same(z[i],z[j])
        assert delta<1e-10 if agree else delta>1e-6
        count+=int(agree)
        other+=int(agree and swap(z[i])!=z[j])
    assert (count,other)==(33,26)
    print("ternary grid, tables, ties, non-exchange ties",3**12,len(T),count,other)
