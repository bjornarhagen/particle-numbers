"""Take independent small steps for the mixed copy and test the instant readout."""
from math import exp


def evolve(u,v,x,n):
    dt=1/n
    y=0.
    for i in range(n):
        y+=u*v*dt
        # Implicit midpoint for the two independent linear source equations.
        q=(1-dt*x/2)/(1+dt*x/2)
        u*=q
        v/=q
    return u,v,y


if __name__=="__main__":
    u,v=2.,3.
    for x in (.57,-.91,.34):
        a,b=u,v
        u,v,y=evolve(u,v,x,32768)
        assert max(abs(u-a*exp(-x)),abs(v-b*exp(x)),abs(y-6))<2e-9
    assert max(abs(u-2),abs(v-3))<2e-9
    print("centered mixed probe restored both coordinates")
    u,v,y=evolve(u,v,.1,32768)
    assert abs(y-6)<2e-9 and abs(u-2)>.18
    print("uncentered probe",round(y,6),round(u,6),round(v,6))
    # One extra linear scalar can suffice on a known integer grid.
    pairs=[(a,b) for a in range(-7,8) for b in range(-7,8)]
    assert len({a+15*b for a,b in pairs})==len(pairs)
    print("finite codebook is a separate case",len(pairs))
