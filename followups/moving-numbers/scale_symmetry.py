"""Numerical full Jacobian test and the fold of the unrestricted optimum."""
import numpy as np
from reversible_scale import lift


if __name__=="__main__":
    rng=np.random.default_rng(246)
    om=np.zeros((4,4))
    om[2,0]=om[3,1]=1
    om-=om.T.copy()
    for i in range(200):
        x=np.array([rng.uniform(-2,2),rng.uniform(.55,1),.17,-.21])
        h=1e-6
        f=lambda p:np.array(lift(*p,.25))
        j=np.column_stack([(f(x+h*v)-f(x-h*v))/(2*h) for v in np.eye(4)])
        assert abs(j.T@om@j-om).max()<1e-7
    print("symplectic checks",200)
    c=8/5
    q=lambda z:c*z*(2-c*z)
    assert abs(q(.25)-q(1))<1e-14
    print("two inputs, same scale",round(q(.25),6),round(q(1),6))
