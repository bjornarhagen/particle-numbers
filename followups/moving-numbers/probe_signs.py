"""A sign-count check via independent coordinates in a finite circulant."""
from itertools import combinations
import numpy as np


if __name__=="__main__":
    N=211
    count=0
    for k in range(1,5):
        for indices in combinations(range(1,10),k):
            keep=[]
            for j in range(N-max(indices)):
                if all(j-d not in keep for d in indices):
                    keep.append(j)
            assert len(keep)*(k+1)>=N-max(indices)
            x=2*np.pi*np.arange(N)/N
            f=sum(np.cos(d*x+.77*d)+.1*np.sin(d*x) for d in indices)
            assert min((f>=-1e-10).sum(),(f<=1e-10).sum())>=len(keep)
            count+=1
    print("finite sign counts",count)
