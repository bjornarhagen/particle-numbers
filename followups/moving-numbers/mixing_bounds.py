"""Bracket the hidden weights using integer ratios of individual output coordinates."""
from fractions import Fraction as Q
import numpy as np
from blind_tables import table, law_list


if __name__=="__main__":
    worst=Q(0)
    for z in law_list():
        T=np.asarray(table(z),dtype=object)
        L=T.sum(axis=0).T
        M=np.eye(3,dtype=object)
        last={}
        for k in range(1,19):
            M=L@M
            for j in (1,2):
                vals=[Q(int(row[j]),int(row[0])) for row in M]
                lo,hi=min(vals),max(vals)
                if j in last:
                    assert last[j][0]<=lo<=hi<=last[j][1]
                last[j]=lo,hi
                r=Q(int(sum(M[:,j])),int(sum(M[:,0])))
                assert lo<=r<=hi
                if k==18:
                    worst=max(worst,hi-lo)
    print("largest interval width after eighteen layers","%.5g"%float(worst))
