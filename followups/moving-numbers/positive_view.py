"""Recover a positive reading after the structural filter, withholding ordinary weights."""
import numpy as np
from blind_tables import law_list, table


def fit(T):
    # Row j of B stores all outputs for input j when pooled with every left partner.
    B=T.sum(axis=0)
    w,v=np.linalg.eig(B)
    i=np.argmax(w.real)
    a=v[:,i].real
    return a/a[0]


if __name__=="__main__":
    count=0
    for z in law_list():
        T=np.asarray(table(z))
        w=fit(T)
        assert min(w)>0 and abs(T@w-np.outer(w,w)).max()<1e-12
        print("weights",*(round(float(x),7) for x in w))
        count+=1
    assert count==13
    print("all basis products",9*count)
