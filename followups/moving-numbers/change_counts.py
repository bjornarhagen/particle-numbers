"""Sample every proposed alternate row independently using a right-bath weight."""
from itertools import product
import numpy as np
from blind_tables import table, mixing
from drop_associativity import readings


if __name__=="__main__":
    for cap in (1,2):
        words=list(product(range(cap+1),repeat=3))
        candidates=np.array(words)
        total=keep=0
        for z,ok in readings(cap):
            if not ok:
                continue
            T=np.array(table(z))
            M=T[:,0]+2*T[:,1]+3*T[:,2]
            h=np.ones(3)
            for _ in range(80):
                h=M@h
                h=h/h[0]
            assert np.max(abs(T@h-np.outer(h,h)))<1.e-10
            for j,original in enumerate(z):
                errors=abs((candidates-original)@h)
                assert not np.any((errors>1.e-9) & (errors<1.e-6))
                for i in np.flatnonzero(errors<=1.e-9):
                    if words[i]!=original:
                        total+=1
                        keep+=int(mixing(table(z[:j]+(words[i],)+z[j+1:])))
        assert (total,keep)=={1:(40,12),2:(3084,1872)}[cap]
        print("cap, scalar matches, mixing matches",cap,total,keep)
