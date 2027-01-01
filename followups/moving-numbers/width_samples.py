"""Independent sample test with equal budgets and a deliberately naive observer."""
import numpy as np
from math import pi


def draw(shape,size,rng):
    if shape=="uniform": return rng.uniform(-1,1,size)
    if shape=="endpoints": return rng.choice([-1.,1.],size)
    return np.cos(rng.uniform(0,2*pi,size))


if __name__=="__main__":
    rng=np.random.default_rng(237)
    for shape,k,limit in (("endpoints",pi/2,1.),("circle",2.404825557695773,1.5),("uniform",pi,2.75)):
        residual=[]
        scaled=[]
        mistakes=0
        for _ in range(160):
            x=draw(shape,1024,rng)
            y=rng.choice([-1.,1.],1024)
            u=x+.2*y
            v=y+3*u
            f=np.sin(k*u)
            b=(v@f)/(u@f)
            scaled.append(32*(b-3))
            residual.append((u@v)/(u@u)-3)
            mistakes+=int(abs(b-3)>.2)
        observed=np.std(scaled)
        print(shape,round(float(observed),4),round(float(np.mean(residual)),4),mistakes)
        assert 0.7*limit<observed<1.4*limit
        assert np.mean(residual)>.12
