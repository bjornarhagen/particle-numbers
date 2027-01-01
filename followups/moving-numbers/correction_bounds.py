"""Extrapolation weights at alternating points certify optimality independently."""
from math import cos,pi,atanh,tanh,prod
from best_correction import gate


if __name__=="__main__":
    for d in (.1,.3,.7):
        a=d*d
        for k in range(1,6):
            n=2**k
            points=[(1+a-(1-a)*cos(pi*j/n))/2 for j in range(n+1)]
            weights=[prod(-t/(x-t) for i,t in enumerate(points) if i!=j)
                     for j,x in enumerate(points)]
            # Interpolation at zero is a signed sum. Sum positive weights times
            # a guaranteed floor and subtract the negative mass times the cap.
            bound=-sum(v for v in weights if v<0)/sum(v for v in weights if v>0)
            goal=tanh(n*atanh(d))**2
            assert abs(bound-goal)<1e-11
            for j,x in enumerate(points):
                _,z,_=gate(0.,x,a,k)
                assert abs(z-(goal if j%2==0 else 1.))<2e-11
    print("interpolation bounds and alternating-value comparisons",15)
