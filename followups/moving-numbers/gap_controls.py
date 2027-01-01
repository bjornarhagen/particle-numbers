"""Check unrelated positive tables and raw associators on shrinking perturbations."""
from itertools import product
import numpy as np
from fractions import Fraction as Q
from reader_gap import family


if __name__=="__main__":
    for n in (4,16,256,65536):
        T,w,lam,eps=family(Q(1,n))
        worst=0
        for i,j,k in product(range(3),repeat=3):
            h=T[i,j]@T[:,k,:]-T[j,k]@T[i,:,:]
            worst=max(worst,max(map(abs,h)))
        assert worst<=4*eps
        print("largest component of triple defect",worst)
    rng=np.random.default_rng(280)
    count=0
    for m in range(2,7):
        for _ in range(30):
            T=rng.uniform(.001,2,(m,m,m))
            T[0]=T[:,0]=np.eye(m)
            L=T.sum(axis=0).T
            vec,base=np.linalg.eig(L.T)
            j=vec.real.argmax()
            w=(base[:,j]/base[0,j]).real
            assert min(w)>0
            P=L.T*w/(vec[j].real*w[:,None])
            loss=max(abs(x-y).sum() for x,y in product(P,repeat=2))/2
            for i in range(m):
                f=(T[:,i,:]@w)/w
                assert (1-loss)*np.ptp(f)<=np.ptp(P@f-f)+1e-10
                count+=1
    print("numerical spread bounds",count)
