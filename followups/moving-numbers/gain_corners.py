"""Finite differences of the forward map and signs of conjugate errors."""
import numpy as np
from minimal_recoil import optimal


def forward(n,z,d,B):
    lo,hi=d,1.
    for _ in range(60):
        mid=(lo+hi)/2
        if optimal(d,B,mid)[1]<z:
            lo=mid
        else:
            hi=mid
    return np.array([n*mid/z,mid])


if __name__=="__main__":
    checked=0
    for d in (.1,.5,.8):
        for B in (0.,.5,1.,7.):
            for t in np.linspace(d,1,18)[1:-1]:
                C,z,a,b=optimal(d,B,t)
                x=np.array([B*z,z])
                f=lambda x:forward(*x,d,B)
                h=1.e-6
                j=np.column_stack([(f(x+h*v)-f(x-h*v))/(2*h) for v in np.eye(2)])
                dual=np.linalg.inv(j).T
                gain=max(np.linalg.norm(dual@v,ord=np.inf) for v in ((1,1),(-1,1)))
                assert abs(gain-C)<2.e-6
                checked+=1
    print("dual corner checks",checked)
    for d in (.1,.5,.8):
        C,_,_,_=optimal(d,1.,d)
        assert abs(C-(1+d+d**.5))<1e-13
        print("floor, affine, optimal, rational at unit scale",d,
              round(2+d,6),round(C,6),round(1+2/d,6))
