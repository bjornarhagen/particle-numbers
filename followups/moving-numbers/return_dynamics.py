"""Integrate every canonical coordinate at fixed steps, without an event list."""
import numpy as np
from math import pi, sin, cos
from return_energy import evaluate


def setup(a=2,b=3,gap=4):
    h=20
    T=pi*h/2
    origins=np.array([-4,-4-gap,12.])
    z=np.array([[-4.,1.,0.,a],[-4-gap,1.,0.,b],[12.,-1.,0.,0.],
                [-8-2*T,2.,0.,0.]])
    wires=[(0,2,1,"horizontal",1),(1,2,1,"shear",1),(2,3,-1,"vertical",1)]
    return z,origins,h,wires


def solve(steps,gap=4,a=2,b=3):
    z,origins,h,wires=setup(a,b,gap)
    dt=2*pi*h/steps
    start=z.copy()
    def rhs(q):
        return evaluate(q,origins,h,wires)
    initial=rhs(z)[0]
    worst=orbit=canonical=recoil=0
    for j in range(steps):
        energy,k1=rhs(z)
        t=j*dt
        worst=max(worst,abs(energy-initial))
        orbit=max(orbit,abs(z[0,0]-origins[0]-h*sin(t/h)))
        canonical=max(canonical,abs(z[1,1]-cos(t/h)))
        recoil=max(recoil,abs(z[1,2]))
        k2=rhs(z+dt*k1/2)[1]
        k3=rhs(z+dt*k2/2)[1]
        k4=rhs(z+dt*k3)[1]
        z+=dt/6*(k1+2*k2+2*k3+k4)
    return np.array([z[-1,3],abs(z[:-1]-start[:-1]).max(),worst,orbit,canonical,recoil])


if __name__=="__main__":
    for gap in (4,0):
        for n in (8192,16384,32768):
            out=solve(n,gap)
            print(gap,n,*("%.8g"%v for v in out))
        value,state,energy,orbit,canonical,recoil=out
        assert energy<1.1e-5 and canonical>10 and recoil>1
        if gap:
            assert abs(value-6)<2e-6 and state<1e-5 and orbit<1e-7
        else:
            assert abs(value+.31088)<1e-5 and state>19 and orbit>29
