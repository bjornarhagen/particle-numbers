"""Integrate the continuum on each piece via the characteristic grid."""
import numpy as np
from current_grid import cross_grid


ex,ey,ez = np.eye(3)
directions = dict(x=ex,y=ey,X=-ex,Y=-ey)
for word,target in [("xyYX",ex),("xyXY",-ey),("yXYx",-ez)]:
    last = None
    for n in (16,32,64,128):
        a = np.repeat([directions[t] for t in word],n,axis=0)/n
        b = np.tile(ex,(n,1))/(100*n)
        r,l = cross_grid(a,b,np.pi/2)
        value = 100*l.sum(axis=0)
        assert np.linalg.norm(value-target)<.1
        if word=="xyYX":
            assert np.linalg.norm(value-ex)<1e-12
        assert np.linalg.norm(r.sum(axis=0)-l.sum(axis=0)+ex/100)<1e-12
        if last is not None and n==128:
            assert np.linalg.norm(value-last)<.001
        last = value
    print(word,"128 intervals per leg",*(f"{x:.6f}" for x in value))
