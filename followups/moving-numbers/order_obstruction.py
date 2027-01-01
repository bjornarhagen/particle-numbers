"""Exhaustive four-species binary search with necessary partial associativity tests."""
from itertools import product
import numpy as np


def search():
    E=np.eye(4,dtype=np.int16)
    V=list(product((0,1),repeat=4))
    pairs=np.array(list(product(V,repeat=2)),dtype=np.int16)
    totals=[0]*4
    winners=[]
    for rows in product(V,repeat=3):
        L=np.array([E[1],*rows],dtype=np.int16)
        if not L.any(axis=0).all():
            continue
        totals[0]+=1
        choices=[]
        for j in range(1,4):
            R=np.empty((256,4,4),dtype=np.int16)
            R[:,0]=E[j]
            R[:,1]=L[j]
            R[:,2:]=pairs
            ok=(R@L==L@R).all(axis=(1,2)) & R.any(axis=1).all(axis=1)
            choices.append(R[ok])
        if any(not len(x) for x in choices):
            continue
        ix=np.indices([len(x) for x in choices]).reshape(3,-1)
        count=ix.shape[1]
        totals[1]+=count
        T=np.empty((count,4,4,4),dtype=np.int16)
        T[:,:,0]=E
        for j in range(3):
            T[:,:,j+1]=choices[j][ix[j]]
        T=T[T.any(axis=2).all(axis=(1,2))]
        totals[2]+=len(T)
        for i,j in product((2,3),range(1,4)):
            if not len(T):
                break
            left,right=T[:,i],T[:,:,j]
            T=T[(left@right==right@left).all(axis=(1,2))]
        totals[3]+=len(T)
        winners.extend(t for t in T if not np.array_equal(t,t.transpose(1,0,2)))
    return totals,winners


if __name__=="__main__":
    stats,ordered=search()
    print("pooled rows, candidates, mixing, associative",stats)
    print("ordered",len(ordered))
    assert stats==[2744,48970,38746,118] and len(ordered)==6
