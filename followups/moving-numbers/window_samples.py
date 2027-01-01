"""Independent mixtures with vertical bias tied to the horizontal displacement."""
from math import sqrt
import numpy as np


if __name__=="__main__":
    rng=np.random.default_rng(241)
    for d in (.8,.5,.25):
        values=[]
        for _ in range(640):
            z=rng.choice([-1,1],4096)
            y=z
            u=rng.uniform(-1,1,4096)+(1-d)*z
            mask=abs(u)<=d
            f=3*mask*u/d**3
            v=y+2*u
            a=np.mean(f*y)
            # Remove a pilot value of 2 and estimate its residual.
            b=2+np.mean(f*(v-2*u))
            c=(v[mask]@u[mask])/(u[mask]@u[mask])
            values.append([a,b-2,c-2,np.mean(f*v)-2])
        s=np.std(values,axis=0)*sqrt(4096*d**3/3)
        assert np.all(abs(s[:3]-1)<.14)
        print("normalized spread",d,*(round(float(q),3) for q in s))
    # Exact probability that all samples miss the good interior.
    assert (1-.25)**8>.1
    print("no retained points, d=1/4, N=8",round(.75**8,5))
