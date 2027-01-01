"""Direct conditioning test and a rank-deficient pair with two surviving readings."""
from itertools import product
import numpy as np


if __name__=="__main__":
    rng=np.random.default_rng(273)
    for h in (1.,.1,.01,.001):
        A=np.diag([1.,h,h])
        w=np.array([1.,0.,0.])
        error=0
        for j in range(100):
            E=rng.normal(size=(3,3))
            E[0,:]=0
            E*=1e-5/np.linalg.norm(E,2)
            u=np.linalg.solve(A+E,A@w)
            loss=np.linalg.norm(w-u)
            assert loss<=1e-5/(h-1e-5)
            error=max(error,loss)
        print("intervention, maximum error",h,round(error,7))
    # Two ordinary scalars and a hidden coordinate attached to the second.
    def gate(a,b,k):
        x,y,z=a
        u,v,w=b
        return x*u,y*v,y*w+z*v+k*z*w
    E=[(1,0,0),(0,1,0),(0,0,1)]
    differences=[]
    for x,y in product(E,repeat=2):
        a,b=gate(x,y,0),gate(x,y,1)
        differences.append(np.subtract(a,b))
        assert a[:2]==b[:2]==(x[0]*y[0],x[1]*y[1])
    assert np.linalg.matrix_rank(differences)==1
    assert all(gate((1,1,0),x,k)==x for x in E for k in (0,1))
    print("rank one difference, two common readers")
